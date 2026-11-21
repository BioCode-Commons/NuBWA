/* P4 / B10: pipelined I/O for bwa-mem2.
 *
 * Threads:
 *   - one parser thread per input file (inflate + kseq parse + record copy),
 *     feeding bounded block queues;
 *   - one batcher thread that assembles batches with exactly the stock rules
 *     of bseq_read_orig() (chunk-size rule, even-count break, read ids);
 *   - the calling thread, which runs the stock compute step (kt_pipeline step 1);
 *   - one writer thread that writes the SAM text in large buffers and frees
 *     the batch.
 * At most PIPEIO_MAX_LIVE batches are alive at any time (stock: 3). On top of
 * that, each parser may hold a bounded read-ahead (see PIPEIO_* constants).
 * Parsers emit explicit events (record / negative kseq_read result) so that the
 * batcher reproduces stock termination and resumption on malformed input.
 * BWA_IO_STOCK=1, or any non-regular-file input (pipe, FIFO, stdin, command
 * pipe), selects the original two-thread pipeline.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <pthread.h>
#include <deque>
#include <sys/stat.h>
#include <vector>
#include "fastmap.h"
#if defined(BWAOPT_P4_PACKED_RECORDS) && defined(__AVX512BW__)
#define BWAOPT_P4_PACKED_ENABLED
#include "owner.h"
#endif
#include "profiling.h"
#include "teardown_overlap.h"
#ifdef BWAOPT_FIRST_BWT_PILOT
#include "first_bwt.h"
#include <algorithm>
#include <new>
#endif
#ifdef BWAOPT_FIRST_BWT_MARKERS
#include <atomic>
#endif

#define PIPEIO_MAX_LIVE 3
#define PIPEIO_BLOCK    2048                 // events per block
#define PIPEIO_BLOCK_BYTES (64ull << 20)     // bytes per block
#define PIPEIO_QBLOCKS  6                    // blocks queued per stream
#define PIPEIO_Q_BYTES  (192ull << 20)       // bytes queued per stream
#define PIPEIO_STOCK_WORKERS 2
#define WBUF_SZ         (8u << 20)

#ifdef BWAOPT_MEASURE
static inline double now_s()
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

#endif
#ifdef BWAOPT_MEASURE
#define P4_MEASURE(...) __VA_ARGS__
#else
#define P4_MEASURE(...)
#endif

namespace {

struct Ev {
    bseq1_t r;
    int rc;  // rc >= 0: record; rc < 0: kseq_read result
    bool clean_eof;
#ifdef BWAOPT_P4_PACKED_ENABLED
    bool packed;
#endif
};
struct Block { std::vector<Ev> v; size_t bytes; Block() : bytes(0) {} };

#ifdef BWAOPT_P4_PACKED_ENABLED
static_assert(sizeof(Ev) == 56 && sizeof(bseq1_t) == 48);
struct Packet { ktp_data_t data; const unsigned char *owners; };
static inline ktp_data_t *packet_data(Packet *packet) { return &packet->data; }

static inline void append(bseq1_t *seqs, int64_t &n, int64_t &size, Ev &event,
                          unsigned char *owners)
{
    event.r.id = n;
    seqs[n] = event.r;
    if (event.packed) p4_owner::mark(owners, n);
    ++n;
    size += event.r.l_seq;
}
#else
using Packet = ktp_data_t;
static inline ktp_data_t *packet_data(Packet *packet) { return packet; }
#endif

#ifdef BWAOPT_FIRST_BWT_PILOT
struct ComputeEvent {
    union { Packet *packet; bseq1_t *snapshot; };
    int begin = 0, count = 0;
    ComputeEvent(Packet *p = nullptr) : packet(p) {}
    ComputeEvent(bseq1_t *p, int first, int n) : snapshot(p), begin(first), count(n) {}
};
constexpr size_t prefix_budget = 60ull << 20;
constexpr int prefix_stripes = 4;
#else
using ComputeEvent = Packet *;
#endif

#ifdef BWAOPT_FIRST_BWT_MARKERS
struct FirstIoTrace {
    bool enabled;
    std::atomic<bool> done{false};
};
struct ParserSample {
    std::atomic<uint64_t> cpu{0}, push_wait{0};
};
#endif

static void free_rec(Ev &event)
{
    bseq1_t &r = event.r;
#ifdef BWAOPT_P4_PACKED_ENABLED
    p4_owner::release(r, event.packed);
    event.packed = false;
#else
    free(r.name); free(r.comment); free(r.seq); free(r.qual); free(r.sam);
#endif
    memset(&r, 0, sizeof(r));
}
static void free_block(Block *b)
{
    if (!b) return;
    for (size_t i = 0; i < b->v.size(); ++i) if (b->v[i].rc >= 0) free_rec(b->v[i]);
    delete b;
}

/* Startup gate: no thread consumes input before every thread exists. */
struct Gate {
    pthread_mutex_t mu; pthread_cond_t cv; int state;   // 0 wait, 1 go, -1 abort
    Gate() : state(0) { pthread_mutex_init(&mu, 0); pthread_cond_init(&cv, 0); }
    ~Gate() { pthread_cond_destroy(&cv); pthread_mutex_destroy(&mu); }
    int wait() { pthread_mutex_lock(&mu); while (!state) pthread_cond_wait(&cv, &mu); int s = state; pthread_mutex_unlock(&mu); return s; }
    void set(int s) { pthread_mutex_lock(&mu); state = s; pthread_cond_broadcast(&cv); pthread_mutex_unlock(&mu); }
};

struct AfterPop {
    size_t remaining;
    bool closed, cancelled, clean_close;
    bool final() const { return closed && !cancelled && clean_close && remaining == 0; }
};

/* Bounded blocking queue (count and byte bound) with cancellation. */
template <class T> struct BQ {
    pthread_mutex_t mu;
    pthread_cond_t  not_empty, not_full;
    std::deque<T>   q;
    std::deque<size_t> w;
    size_t          cap, maxw, curw;
    bool            closed, cancelled, clean_close;
    P4_MEASURE(double wait_push, wait_pop;) // seconds blocked
    BQ(size_t c, size_t mw = (size_t)-1) : cap(c), maxw(mw), curw(0), closed(false), cancelled(false), clean_close(false) P4_MEASURE(, wait_push(0), wait_pop(0)) {
        pthread_mutex_init(&mu, 0); pthread_cond_init(&not_empty, 0); pthread_cond_init(&not_full, 0);
    }
    ~BQ() { pthread_cond_destroy(&not_empty); pthread_cond_destroy(&not_full); pthread_mutex_destroy(&mu); }
    bool full(size_t add) { return q.size() >= cap || (!q.empty() && curw + add > maxw); }
    /* false: cancelled, the item was NOT queued (caller keeps ownership) */
    bool push(const T &v, size_t wt = 0
#ifdef BWAOPT_FIRST_BWT_MARKERS
              , uint64_t *first_wait_ns = nullptr
#endif
              ) {
        pthread_mutex_lock(&mu);
        if (!cancelled && full(wt)) {
    P4_MEASURE(double t = now_s();)
#ifdef BWAOPT_FIRST_BWT_MARKERS
            const uint64_t begin = first_wait_ns ? teardown::monotonic_ns() : 0;
#endif
            while (!cancelled && full(wt)) pthread_cond_wait(&not_full, &mu);
#ifdef BWAOPT_FIRST_BWT_MARKERS
            if (first_wait_ns) *first_wait_ns += teardown::monotonic_ns() - begin;
#endif
    P4_MEASURE(wait_push += now_s() - t;)
        }
        if (cancelled) { pthread_mutex_unlock(&mu); return false; }
        q.push_back(v); w.push_back(wt); curw += wt;
        pthread_cond_signal(&not_empty);
        pthread_mutex_unlock(&mu);
        return true;
    }
#ifdef BWAOPT_FIRST_BWT_PILOT
    // A prefix is optional. Roll back a partial enqueue without moving
    // descriptor ownership or blocking the ordinary batch producer.
    bool offer_prefix(const T &v) {
        pthread_mutex_lock(&mu);
        if (closed || full(0)) { pthread_mutex_unlock(&mu); return false; }
        try {
            w.push_back(0);
            try { q.push_back(v); }
            catch (const std::bad_alloc &) { w.pop_back(); throw; }
        } catch (const std::bad_alloc &) {
            pthread_mutex_unlock(&mu);
            return false;
        }
        pthread_cond_signal(&not_empty);
        pthread_mutex_unlock(&mu);
        return true;
    }
#endif
    void close(bool clean = false) {
        pthread_mutex_lock(&mu); closed = true; clean_close = clean;
        pthread_cond_broadcast(&not_empty); pthread_cond_broadcast(&not_full); pthread_mutex_unlock(&mu);
    }
    void cancel() {
        pthread_mutex_lock(&mu); cancelled = true; closed = true;
        pthread_cond_broadcast(&not_empty); pthread_cond_broadcast(&not_full); pthread_mutex_unlock(&mu);
    }
    bool is_cancelled() { pthread_mutex_lock(&mu); bool c = cancelled; pthread_mutex_unlock(&mu); return c; }
    bool pop(T &v, AfterPop *state = nullptr) {   // false when closed and drained
        pthread_mutex_lock(&mu);
        if (q.empty() && !closed) {
    P4_MEASURE(double t = now_s();)
            while (q.empty() && !closed) pthread_cond_wait(&not_empty, &mu);
    P4_MEASURE(wait_pop += now_s() - t;)
        }
        bool ok = !q.empty();
        if (ok) {
            v = q.front();
            q.pop_front();
            curw -= w.front();
            w.pop_front();
            if (state) *state = {q.size(), closed, cancelled, clean_close};
            pthread_cond_broadcast(&not_full);
        }
        pthread_mutex_unlock(&mu);
        return ok;
    }
};

struct Stream {
    void *ks;
    int copy_comment;
#ifdef BWAOPT_P4_PACKED_ENABLED
    bool packed = false;
#endif
    Gate *gate;
    BQ<Block*> q;
    pthread_t th; bool started;
#ifdef BWAOPT_FIRST_BWT_MARKERS
    FirstIoTrace *first_trace = nullptr;
    ParserSample first_sample;
#endif
    P4_MEASURE(double busy;)           // total thread wall time (inflate+parse), s
    // consumer side
    Block *cur; size_t idx; bool ended, clean_end;
    Stream(void *k, int cc, Gate *g) : ks(k), copy_comment(cc), gate(g), q(PIPEIO_QBLOCKS, PIPEIO_Q_BYTES), started(false) P4_MEASURE(, busy(0)), cur(0), idx(0), ended(false), clean_end(false) {}
    ~Stream() { drain(); }
    /* free everything unconsumed; call after the parser thread has been joined */
    void drain() {
        if (cur) {
            for (size_t i = idx; i < cur->v.size(); ++i) if (cur->v[i].rc >= 0) free_rec(cur->v[i]);
            delete cur; cur = 0;
        }
        Block *b;
        pthread_mutex_lock(&q.mu);
        while (!q.q.empty()) { b = q.q.front(); q.q.pop_front(); free_block(b); }
        pthread_mutex_unlock(&q.mu);
    }
    /* next kseq_read-equivalent event; after the end it keeps returning -1 */
    void next(Ev *out) {
        for (;;) {
            if (ended) { out->rc = -1; return; }
            if (cur && idx < cur->v.size()) {
                *out = cur->v[idx++];
                if (out->rc == -1) {
                    ended = true;
                    clean_end = out->clean_eof;
                }
                return;
            }
            delete cur; cur = 0; idx = 0;
            if (!q.pop(cur)) { ended = true; }
        }
    }
};

void *stream_thread(void *arg)
{
    Stream *s = (Stream*) arg;
    if (s->gate->wait() < 0) return 0;
#ifdef BWAOPT_FIRST_BWT_MARKERS
    const bool trace = s->first_trace && s->first_trace->enabled;
    const uint64_t cpu_start = trace ? first_bwt::thread_cpu_ns() : 0;
    uint64_t wait_ns = 0;
#endif
    P4_MEASURE(double t0 = now_s();)
    Block *b = new Block(); b->v.reserve(PIPEIO_BLOCK);
    Ev e;
    bool run = true;
    while (run) {
        memset(&e, 0, sizeof(e));
#ifdef BWAOPT_P4_PACKED_ENABLED
        if (s->packed)
            e.rc = bseq_read_one_packed(s->ks, &e.r, s->copy_comment, e.packed, p4_owner::force_fallback());
        else
#endif
        e.rc = bseq_read_one(s->ks, &e.r, s->copy_comment);
        if (e.rc >= 0)
            b->bytes += (e.r.name ? strlen(e.r.name) : 0) + (e.r.comment ? strlen(e.r.comment) : 0) + 2 * (size_t) e.r.l_seq + 64;
        else if (e.rc == -1) {
            // Only the parser thread touches this gzip stream until it joins.
            gzFile input = static_cast<kseq_t *>(s->ks)->f->f;
            int status;
            gzerror(input, &status);
            e.clean_eof = gzeof(input) && (status == Z_OK || status == Z_STREAM_END);
            run = false;
        }
        b->v.push_back(e);
        if (!run || b->v.size() >= PIPEIO_BLOCK || b->bytes >= PIPEIO_BLOCK_BYTES) {
    P4_MEASURE(s->busy = now_s() - t0 - s->q.wait_push;)
            size_t wt = b->bytes;
#ifdef BWAOPT_FIRST_BWT_MARKERS
            const bool sample = trace && !s->first_trace->done.load(std::memory_order_relaxed);
            if (sample)
                s->first_sample.cpu.store(first_bwt::thread_cpu_ns() - cpu_start, std::memory_order_relaxed);
            const bool queued = s->q.push(b, wt, sample ? &wait_ns : nullptr);
            if (sample) s->first_sample.push_wait.store(wait_ns, std::memory_order_relaxed);
#else
            const bool queued = s->q.push(b, wt);
#endif
            if (!queued) { free_block(b); b = 0; break; }   // cancelled
            b = 0;
            if (!run) break;
            b = new Block(); b->v.reserve(PIPEIO_BLOCK);
        }
    }
    free_block(b);
    P4_MEASURE(s->busy = now_s() - t0 - s->q.wait_push;)
    s->q.close();
    return 0;
}

/* live-batch token counter */
struct Tokens {
    pthread_mutex_t mu; pthread_cond_t cv; int n; P4_MEASURE(double waited;)
    Tokens(int k) : n(k) P4_MEASURE(, waited(0)) { pthread_mutex_init(&mu, 0); pthread_cond_init(&cv, 0); }
    ~Tokens() { pthread_cond_destroy(&cv); pthread_mutex_destroy(&mu); }
    void acquire() {
        pthread_mutex_lock(&mu);
        if (n == 0) { P4_MEASURE(double t = now_s();) while (n == 0) pthread_cond_wait(&cv, &mu); P4_MEASURE(waited += now_s() - t;) }
        --n; pthread_mutex_unlock(&mu);
    }
    void release() { pthread_mutex_lock(&mu); ++n; pthread_cond_signal(&cv); pthread_mutex_unlock(&mu); }
};

struct Ctx {
    ktp_aux_t *aux;
    Stream *s1, *s2;
    BQ<ComputeEvent> *to_compute;
    BQ<Packet*> *to_write;
#ifdef BWAOPT_FIRST_BWT_PILOT
    int prefix_limit;
#endif
#ifdef BWAOPT_FIRST_BWT_MARKERS
    FirstIoTrace *first_trace;
#endif
    Tokens *tokens;
    Gate *gate;
    P4_MEASURE(double batcher_busy, batcher_wait;)   // service time / blocked on parsers+tokens
    P4_MEASURE(double writer_busy, writer_wait;)
    P4_MEASURE(double write_only, free_only;)
    int64_t nbatches;
};

static bool valid_final_pairs(const ktp_data_t &batch)
{
    for (int i = 0; i < batch.n_seqs; i += 2) {
        const auto &a = batch.seqs[i], &b = batch.seqs[i + 1];
        if (a.l_seq <= 0 || b.l_seq <= 0 || strcmp(a.name, b.name) != 0) return false;
    }
    return true;
}

#ifdef BWAOPT_FIRST_BWT_PILOT
static bool option_enabled()
{
#if defined(BWAOPT_EXPERIMENTAL) || defined(BWAOPT_CHAIN_DUMP) || defined(BWAOPT_MEASURE)
    return false;
#else
    const char *value = getenv("BWAOPT_FIRST_BWT");
    if (!value || strcmp(value, "1") != 0 || bwa_verbose >= 4) return false;
    for (const char *key : {"BWAOPT_SMEM_DUMP", "BWAOPT_CHAIN_DUMP_FILE", "BWAOPT_BSW_DUMP", "BWAOPT_B6_SIM",
                            "BWAOPT_BSW_TICKS", "BWAOPT_TEST_SMEM_CAP", "BWAOPT_TEST_SMEM_REALLOC"}) {
        const char *diagnostic = getenv(key);
        if (diagnostic && *diagnostic) return false;
    }
    return true;
#endif
}

static bool allow_snapshot(int published)
{
#ifdef BWAOPT_FIRST_BWT_VERIFY
    const char *limit = getenv("BWAOPT_FIRST_BWT_TEST_ALLOC_FAIL_AFTER");
    if (limit && published >= atoi(limit)) return false;
#endif
    return true;
}
#endif

#ifdef BWAOPT_FIRST_BWT_MARKERS
static void trace_publication(const Ctx &c, const char *phase, int begin, int end, int64_t bases,
                              uint64_t copied_ns, uint64_t batcher_start)
{
    const auto &a = c.s1->first_sample;
    const auto &b = c.s2->first_sample;
    fprintf(stderr, "[FIRST-BWT] event=%s begin=%d end=%d bases=%lld copy_ns=%llu batcher_cpu_ns=%llu "
                    "parser1_cpu_ns=%llu parser2_cpu_ns=%llu parser1_push_wait_ns=%llu parser2_push_wait_ns=%llu time_ns=%llu\n",
            phase, begin, end, (long long)bases, (unsigned long long)copied_ns,
            (unsigned long long)(first_bwt::thread_cpu_ns() - batcher_start),
            (unsigned long long)a.cpu.load(std::memory_order_relaxed),
            (unsigned long long)b.cpu.load(std::memory_order_relaxed),
            (unsigned long long)a.push_wait.load(std::memory_order_relaxed),
            (unsigned long long)b.push_wait.load(std::memory_order_relaxed),
            (unsigned long long)teardown::monotonic_ns());
}
#endif

void *batcher_thread(void *arg)
{
    Ctx *c = (Ctx*) arg;
    ktp_aux_t *aux = c->aux;
    if (c->gate->wait() < 0) { c->to_compute->close(); return 0; }
    // Stock runs two pipeline workers; each empty read result (seqs == 0, which also
    // happens after a malformed record at the start of a batch) retires one worker, and the
    // pipeline ends when both are retired. Reproduce that: stop after PIPEIO_STOCK_WORKERS
    // empty results, keep reading after fewer.
    int empties = 0;
    bool input_ok = true;
#ifdef BWAOPT_FIRST_BWT_PILOT
    int divisor = c->prefix_limit ? 16 : 1;
    int published = 0;
    int offers = 0;
#endif
#ifdef BWAOPT_FIRST_BWT_MARKERS
    bool trace_first = c->first_trace->enabled;
    const uint64_t batcher_start = trace_first ? first_bwt::thread_cpu_ns() : 0;
#endif
    for (;;) {
    P4_MEASURE(double tw = now_s();)
        c->tokens->acquire();
    P4_MEASURE(double t0 = now_s();)
    P4_MEASURE(c->batcher_wait += t0 - tw;)
        uint64_t tim = __rdtsc();

        int64_t size = 0, n = 0, m = 0;
        bseq1_t *seqs = 0;
        Ev e1, e2;
    P4_MEASURE(double blocked0 = c->s1->q.wait_pop + (c->s2 ? c->s2->q.wait_pop : 0);)
        for (;;) {   // same control flow as bseq_read_orig
            c->s1->next(&e1);
            if (e1.rc < 0) {
                if (e1.rc != -1) input_ok = false;
                break;
            }
            if (c->s2) {
                c->s2->next(&e2);
                if (e2.rc < 0) {
                    input_ok = false;
                    fprintf(stderr, "[W::%s] the 2nd file has fewer sequences.\n", "bseq_read_orig");
                    free_rec(e1);
                    break;
                }
            }
#ifdef BWAOPT_P4_PACKED_ENABLED
            if (n + 2 > m) {
                if (c->s1->packed) p4_owner::grow(seqs, m, n);
                else { m = m ? m << 1 : 256; seqs = (bseq1_t*) realloc(seqs, m * sizeof(bseq1_t)); }
            }
            auto *owners = c->s1->packed ? p4_owner::bitmap(seqs, m) : nullptr;
            append(seqs, n, size, e1, owners);
            if (c->s2) append(seqs, n, size, e2, owners);
#else
            if (n + 2 > m) { m = m ? m << 1 : 256; seqs = (bseq1_t*) realloc(seqs, m * sizeof(bseq1_t)); }
            e1.r.id = n; seqs[n++] = e1.r; size += e1.r.l_seq;
            if (c->s2) { e2.r.id = n; seqs[n++] = e2.r; size += e2.r.l_seq; }
#endif
            if (size >= aux->task_size && (n & 1) == 0) break;
#ifdef BWAOPT_FIRST_BWT_PILOT
            if (divisor >= 2 && n % BATCH_SIZE == 0) {
                const int old_divisor = divisor;
                while (divisor >= 2 && size >= aux->task_size / divisor + (aux->task_size % divisor != 0))
                    divisor /= 2;
                if (old_divisor != divisor) {
                    // The limit bounds both the shared backing slab and the
                    // cumulative snapshot bytes. Each event owns only headers.
                    const auto count = n - published;
                    bseq1_t *copy = nullptr;
                    if (n <= c->prefix_limit && allow_snapshot(offers))
                        copy = static_cast<bseq1_t *>(malloc(size_t(count) * sizeof(*copy)));
                    if (copy) {
#ifdef BWAOPT_FIRST_BWT_MARKERS
                        const uint64_t copy_start = trace_first ? teardown::monotonic_ns() : 0;
#endif
                        memcpy(copy, seqs + published, size_t(count) * sizeof(*copy));
                        if (c->to_compute->offer_prefix(ComputeEvent(copy, published, int(count)))) {
#ifdef BWAOPT_FIRST_BWT_MARKERS
                            if (trace_first)
                                trace_publication(*c, "publish", published, int(n), size,
                                                  teardown::monotonic_ns() - copy_start, batcher_start);
#endif
                            published = int(n);
                            ++offers;
                        } else {
                            free(copy);
                            divisor = 1;
                        }
                    } else {
                        divisor = 1;
                    }
                }
            }
#endif
        }
        if (size == 0) {
            if (n != 0) input_ok = false;
            Ev tmp;
            if (c->s2) {
                c->s2->next(&tmp);
                if (tmp.rc >= 0) {
                    fprintf(stderr, "[W::%s] the 1st file has fewer sequences.\n", "bseq_read_orig");
                    free_rec(tmp);
                }
                if (tmp.rc != -1) input_ok = false;
            }
        }
    P4_MEASURE(double blocked = c->s1->q.wait_pop + (c->s2 ? c->s2->q.wait_pop : 0) - blocked0;)
    P4_MEASURE(double t1 = now_s();)
    P4_MEASURE(c->batcher_busy += (t1 - t0) - blocked;)
    P4_MEASURE(c->batcher_wait += blocked;)
        tprof[READ_IO][0] += __rdtsc() - tim;

        fprintf(stderr, "[0000] read_chunk: %ld, work_chunk_size: %ld, nseq: %d\n",
                aux->task_size, size, (int) n);
        if (seqs == 0) { c->tokens->release(); if (++empties >= PIPEIO_STOCK_WORKERS) break; continue; }
        {
            int64_t sz = 0;
            for (int i = 0; i < n; ++i) sz += seqs[i].l_seq;
            fprintf(stderr, "\t[0000][ M::%s] read %d sequences (%ld bp)...\n", "kt_pipeline", (int) n, (long) sz);
        }
        auto *packet = static_cast<Packet *>(calloc(1, sizeof(Packet)));
#ifdef BWAOPT_P4_PACKED_ENABLED
        if (!packet) p4_owner::allocation_failure();
        packet->owners = c->s1->packed ? p4_owner::bitmap(seqs, m) : nullptr;
#endif
        auto *d = packet_data(packet);
        d->n_seqs = (int) n;
        d->seqs = seqs;
#ifdef BWAOPT_FIRST_BWT_PILOT
        divisor = 1;
#endif
#ifdef BWAOPT_FIRST_BWT_MARKERS
        if (trace_first) {
            trace_publication(*c, "packet_ready", 0, int(n), size, 0, batcher_start);
            c->first_trace->done.store(true, std::memory_order_relaxed);
            trace_first = false;
        }
#endif
        c->to_compute->push(ComputeEvent(packet));
    }
    // release parsers that may be blocked on full queues (e.g. unequal mate counts)
    c->s1->q.cancel();
    if (c->s2) c->s2->q.cancel();
    // This is the sole compute-queue publisher. It performs no push after
    // closing and publishes the input verdict under the same queue lock.
    c->to_compute->close(input_ok && c->s1->clean_end && c->s2 && c->s2->clean_end);
    return 0;
}

void *writer_thread(void *arg)
{
    Ctx *c = (Ctx*) arg;
    FILE *fp = c->aux->fp;
    if (c->gate->wait() < 0) return 0;
    char *buf = (char*) malloc(WBUF_SZ);
    size_t used = 0;
    Packet *packet;
    for (;;) {
    P4_MEASURE(double tw = now_s();)
        if (!c->to_write->pop(packet)) break;
        const auto *d = packet_data(packet);
    P4_MEASURE(double t0 = now_s();)
    P4_MEASURE(c->writer_wait += t0 - tw;)
        uint64_t tim = __rdtsc();
        for (int i = 0; i < d->n_seqs; ++i) {
            const char *s = d->seqs[i].sam;
            if (!s) continue;
            size_t l = strlen(s);
            if (l > WBUF_SZ - used) {
                if (used) { fwrite(buf, 1, used, fp); used = 0; }
                if (l > WBUF_SZ) { fwrite(s, 1, l, fp); continue; }
            }
            memcpy(buf + used, s, l); used += l;
        }
        if (used) { fwrite(buf, 1, used, fp); used = 0; }
    P4_MEASURE(double t1 = now_s();)
#ifdef BWAOPT_P4_PACKED_ENABLED
        if (packet->owners) {
            for (int i = 0; i < d->n_seqs; ++i)
                p4_owner::release(d->seqs[i], p4_owner::marked(packet->owners, i));
        } else
#endif
        {
            for (int i = 0; i < d->n_seqs; ++i) {
                free(d->seqs[i].name); free(d->seqs[i].comment);
                free(d->seqs[i].seq); free(d->seqs[i].qual);
                free(d->seqs[i].sam);
            }
        }
        free(d->seqs);
        free(packet);
    P4_MEASURE(double t2 = now_s();)
    P4_MEASURE(c->write_only += t1 - t0; c->free_only += t2 - t1;)
    P4_MEASURE(c->writer_busy += t2 - t0;)
        tprof[SAM_IO][0] += __rdtsc() - tim;
        c->tokens->release();
    }
    fflush(fp);
    free(buf);
    return 0;
}

} // namespace

#ifdef BWAOPT_MEASURE
/* Measurement builds only: align nothing, emit unmapped records. */
static void fake_compute(ktp_data_t *d)
{
    for (int i = 0; i < d->n_seqs; ++i) {
        bseq1_t *s = &d->seqs[i];
        int l = snprintf(0, 0, "%s\t4\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n", s->name, s->seq, s->qual ? s->qual : "*");
        s->sam = (char*) malloc(l + 1);
        snprintf(s->sam, l + 1, "%s\t4\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n", s->name, s->seq, s->qual ? s->qual : "*");
    }
}

#endif

/* Use the pipelined path only for regular-file inputs; anything streaming
   (stdin, FIFO, /dev/stdin, process substitution, kopen command pipes) keeps
   the stock pipeline. Decided from the opened descriptors. */
int pipeio_enabled(int no_mt_io, int nfds, int *fds)
{
    if (no_mt_io) return 0;
    const char *e = getenv("BWA_IO_STOCK");
    if (e && *e && *e != '0') return 0;
    for (int i = 0; i < nfds; ++i) {
        struct stat st;
        if (fds[i] < 0 || fstat(fds[i], &st) != 0 || !S_ISREG(st.st_mode)) return 0;
    }
    return 1;
}

/* Returns 0 on success. Returns non-zero if the pipeline could not be started;
   in that case no input has been consumed and the caller falls back to the stock pipeline. */
int pipeio_run(ktp_aux_t *aux, mem_opt_t *opt, worker_t &w, teardown::ExpandedReference &reference
#ifdef BWAOPT_FIRST_BWT_PILOT
               , bool named_inputs
#endif
               )
{
#ifdef BWAOPT_MEASURE
    const char *sk = getenv("BWAOPT_SKIP_COMPUTE");
    bool skip = sk && *sk && *sk != '0';
#endif
    Gate gate;
    Stream s1(aux->ks, aux->copy_comment, &gate);
    Stream *s2 = aux->ks2 ? new Stream(aux->ks2, aux->copy_comment, &gate) : 0;
#ifdef BWAOPT_P4_PACKED_ENABLED
    const char *owner_option = getenv("BWAOPT_P4_PACKED_OWNER");
    s1.packed = owner_option && strcmp(owner_option, "1") == 0;
    if (s2) s2->packed = s1.packed;
#endif
    const bool paired = s2 && (opt->flag & MEM_F_PE) && !(opt->flag & MEM_F_SMARTPE);
#ifdef BWAOPT_FIRST_BWT_PILOT
    const bool enabled = paired && named_inputs && aux->task_size > 0 && w.nreads >= BATCH_SIZE && option_enabled();
    const size_t capacity = enabled ? std::min(size_t(w.nreads), prefix_budget / sizeof(bseq1_t)) : 0;
    const int prefix_limit = int((capacity / BATCH_SIZE) * BATCH_SIZE);
    // Preserve the whole-packet live limit. At most four extra notices fit
    // before the first packet and do not consume a packet token.
    BQ<ComputeEvent> toc(PIPEIO_MAX_LIVE + (prefix_limit ? prefix_stripes : 0));
#else
    BQ<ComputeEvent> toc(PIPEIO_MAX_LIVE);
#endif
    BQ<Packet*> tow(PIPEIO_MAX_LIVE + 1);
    Tokens tokens(PIPEIO_MAX_LIVE);
    Ctx c; memset((void*)&c, 0, sizeof(c));
    c.aux = aux; c.s1 = &s1; c.s2 = s2; c.to_compute = &toc; c.to_write = &tow; c.tokens = &tokens; c.gate = &gate;
#ifdef BWAOPT_FIRST_BWT_PILOT
    c.prefix_limit = prefix_limit;
    first_bwt::Progress prefix;
#endif
#ifdef BWAOPT_FIRST_BWT_MARKERS
    FirstIoTrace first_trace{paired && named_inputs && first_bwt::trace_enabled()};
    c.first_trace = &first_trace;
    s1.first_trace = &first_trace;
    if (s2) s2->first_trace = &first_trace;
    prefix.trace = first_trace.enabled;
#endif

    P4_MEASURE(double tstart = now_s();)
    pthread_t tb, tw;
    bool st_b = false, st_w = false;
    bool ok = pthread_create(&s1.th, 0, stream_thread, &s1) == 0;
    s1.started = ok;
    if (ok && s2) { ok = pthread_create(&s2->th, 0, stream_thread, s2) == 0; s2->started = ok; }
    if (ok) { ok = pthread_create(&tb, 0, batcher_thread, &c) == 0; st_b = ok; }
    if (ok) { ok = pthread_create(&tw, 0, writer_thread, &c) == 0; st_w = ok; }
    if (!ok) {
        fprintf(stderr, "[W::pipeio] could not start I/O threads; using the stock pipeline\n");
        gate.set(-1);
        if (s1.started) pthread_join(s1.th, 0);
        if (s2 && s2->started) pthread_join(s2->th, 0);
        if (st_b) pthread_join(tb, 0);
        if (st_w) pthread_join(tw, 0);
        delete s2;
        return 1;
    }
#ifdef BWAOPT_FIRST_BWT_MARKERS
    if (prefix.trace) first_bwt::mark("gate_open", 0, prefix_limit, -1);
#endif
    gate.set(1);

    const bool overlap = paired && teardown::overlap_enabled();
    const bool report = teardown::report_enabled();
    P4_MEASURE(double pool_wait = 0, compute_busy = 0;)
    ComputeEvent event;
    for (;;) {
    P4_MEASURE(double t0 = now_s();)
        AfterPop ready{};
#ifdef BWAOPT_FIRST_BWT_MARKERS
        const bool trace_pop = prefix.trace && c.nbatches == 0;
        const uint64_t wait_start = trace_pop ? teardown::monotonic_ns() : 0;
#endif
        if (!toc.pop(event, overlap || report ? &ready : nullptr)) break;
#ifdef BWAOPT_FIRST_BWT_MARKERS
        if (trace_pop)
            fprintf(stderr, "[FIRST-BWT] event=queue_pop prefix=%d wait_ns=%llu time_ns=%llu\n", event.count != 0,
                    (unsigned long long)(teardown::monotonic_ns() - wait_start),
                    (unsigned long long)teardown::monotonic_ns());
#endif
#ifdef BWAOPT_FIRST_BWT_PILOT
        if (event.count) {
            assert(c.nbatches == 0);
            first_bwt::seed_prefix(w, opt, aux->n_processed, event.snapshot, event.begin, event.count, prefix);
            free(event.snapshot);
            continue;
        }
        Packet *packet = event.packet;
#else
        Packet *packet = event;
#endif
        auto *d = packet_data(packet);
        const bool final = paired && d->n_seqs > 0 && (d->n_seqs & 1) == 0 && ready.final();
        const bool valid_pairs = final && valid_final_pairs(*d);
        const bool armed = valid_pairs && overlap;
        if (report)
            fprintf(stderr, "[TEARDOWN] dequeue=%ld reads=%d closed=%d cancelled=%d clean=%d remaining=%zu final=%d valid_pairs=%d armed=%d time_ns=%llu\n",
                    (long)c.nbatches, d->n_seqs, ready.closed, ready.cancelled, ready.clean_close,
                    ready.remaining, final, valid_pairs, armed, (unsigned long long)teardown::monotonic_ns());
    P4_MEASURE(double t1 = now_s();)
    P4_MEASURE(pool_wait += t1 - t0;)
#ifdef BWAOPT_MEASURE
        if (skip) {
            fake_compute(d);
            aux->n_processed += d->n_seqs;
        } else
#endif
        {
#ifdef BWAOPT_FIRST_BWT_PILOT
            auto *first = c.nbatches == 0 && (prefix.reads || prefix.trace) ? &prefix : nullptr;
            if (first && first->trace) first_bwt::mark("packet_arrival", 0, d->n_seqs, armed);
            d = kt_pipeline(aux, 1, d, opt, w, armed ? &reference : nullptr, first);
#else
            d = kt_pipeline(aux, 1, d, opt, w, armed ? &reference : nullptr);
#endif
#ifdef BWAOPT_P4_PACKED_ENABLED
            if (d != &packet->data) std::abort();
#else
            packet = d;
#endif
        }
    P4_MEASURE(compute_busy += now_s() - t1;)
        c.nbatches++;
        tow.push(packet);
    }
    tow.close();
    pthread_join(tb, 0);
    pthread_join(tw, 0);
    pthread_join(s1.th, 0);
    if (s2) pthread_join(s2->th, 0);
    if (report)
        fprintf(stderr, "[TEARDOWN] p4_joined batches=%ld time_ns=%llu\n",
                (long)c.nbatches, (unsigned long long)teardown::monotonic_ns());
    s1.drain(); if (s2) s2->drain();
#ifdef BWAOPT_MEASURE
    double total = now_s() - tstart;

    fprintf(stderr, "[P4-IO] batches %ld, total %.2fs, compute busy %.2fs, pool wait on reader %.2fs (%.3fs/batch, %.1f%%)\n",
            (long) c.nbatches, total, compute_busy, pool_wait,
            c.nbatches ? pool_wait / c.nbatches : 0.0, total > 0 ? 100.0 * pool_wait / total : 0.0);
    fprintf(stderr, "[P4-IO] parser R1 busy %.2fs (blocked-full %.2fs)", s1.busy, s1.q.wait_push);
    if (s2) fprintf(stderr, ", parser R2 busy %.2fs (blocked-full %.2fs)", s2->busy, s2->q.wait_push);
    fprintf(stderr, "\n[P4-IO] batcher service %.2fs, wait(parsers) %.2fs, wait(live-batch token) %.2fs\n",
            c.batcher_busy, c.batcher_wait - tokens.waited, tokens.waited);
    fprintf(stderr, "[P4-IO] writer service %.2fs (write %.2fs, free %.2fs), wait %.2fs\n",
            c.writer_busy, c.write_only, c.free_only, c.writer_wait);
#endif
    delete s2;
    return 0;
}
