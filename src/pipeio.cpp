/* Pipelined FASTQ input and SAM output for bwa-mem2.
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
#include "env_default.h"
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <pthread.h>
#include <cerrno>
#include <deque>
#include <exception>
#include <sys/stat.h>
#include <algorithm>
#include <cassert>
#include <vector>
#include "fastmap.h"
#ifdef BWAOPT_FAST_INPUT
#include "fastq_input.h"
#endif
#include "FMI_search.h"
#include "expanded_reference.h"
#ifdef BWAOPT_BAM
#include "bam_encode.h"
#include "run_trace.h"
#endif
#if defined(BWAOPT_PACKED_RECORDS) && defined(__AVX512BW__)
#define BWAOPT_PACKED_FASTQ
#endif
#if defined(BWAOPT_PACKED_FASTQ) || defined(NUBWA_SRA)
#define BWAOPT_PACKED_RECORDS_ENABLED
#include "owner.h"
#endif
#ifdef NUBWA_SRA
#include "read_source.h"
#endif
#include "profiling.h"
#include "exact_table_builder.h"
#include "teardown_overlap.h"
#include "mempool.h"
#include "thread_report.h"
#include "arena_retain.h"
#ifdef BWAOPT_BAM_SORT
#include "bam_sort.h"
#endif
#include "first_bwt.h"
#include <algorithm>
#include <new>

#define PIPEIO_MAX_LIVE 3
#define PIPEIO_BLOCK    2048                 // events per block
#define PIPEIO_BLOCK_BYTES (64ull << 20)     // bytes per block
#define PIPEIO_QBLOCKS  6                    // blocks queued per stream
#define PIPEIO_Q_BYTES  (192ull << 20)       // bytes queued per stream
#define PIPEIO_STOCK_WORKERS 2
#define WBUF_SZ         (8u << 20)

namespace {

struct Ev {
    bseq1_t r;
    int rc;  // rc >= 0: record; rc < 0: kseq_read result
    bool clean_eof;
#ifdef BWAOPT_PACKED_RECORDS_ENABLED
    bool packed;
#endif
};
struct Block { std::vector<Ev> v; size_t bytes; Block() : bytes(0) {} };

#ifdef BWAOPT_PACKED_RECORDS_ENABLED
static_assert(sizeof(Ev) == 56 && sizeof(bseq1_t) == 48);
struct Packet { ktp_data_t data; const unsigned char *owners; };
static inline ktp_data_t *packet_data(Packet *packet) { return &packet->data; }

static inline void append(bseq1_t *seqs, int64_t &n, int64_t &size, Ev &event,
                          unsigned char *owners)
{
    event.r.id = n;
    seqs[n] = event.r;
    if (event.packed) packed_owner::mark(owners, n);
    ++n;
    size += event.r.l_seq;
}
#else
using Packet = ktp_data_t;
static inline ktp_data_t *packet_data(Packet *packet) { return packet; }
#endif

struct ComputeEvent {
    union { Packet *packet; bseq1_t *snapshot; };
    int begin = 0, count = 0;
    ComputeEvent(Packet *p = nullptr) : packet(p) {}
    ComputeEvent(bseq1_t *p, int first, int n) : snapshot(p), begin(first), count(n) {}
};
constexpr size_t prefix_budget = 60ull << 20;
constexpr int prefix_stripes = 4;


static void free_rec(Ev &event)
{
    bseq1_t &r = event.r;
#ifdef BWAOPT_PACKED_RECORDS_ENABLED
    packed_owner::release(r, event.packed);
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
    pthread_mutex_t mu; pthread_cond_t cv; bool ready;
    Gate() : ready(false) { pthread_mutex_init(&mu, 0); pthread_cond_init(&cv, 0); }
    ~Gate() { pthread_cond_destroy(&cv); pthread_mutex_destroy(&mu); }
    void wait() { pthread_mutex_lock(&mu); while (!ready) pthread_cond_wait(&cv, &mu); pthread_mutex_unlock(&mu); }
    void open() { pthread_mutex_lock(&mu); ready = true; pthread_cond_broadcast(&cv); pthread_mutex_unlock(&mu); }
};

struct AfterPop {
    size_t remaining;
    bool closed, cancelled, clean_close;
    bool final() const { return closed && !cancelled && clean_close && remaining == 0; }
#ifdef NUBWA_SRA
    bool waited = false;
#endif
};

/* Bounded blocking queue (count and byte bound) with cancellation. */
template <class T> struct BQ {
    pthread_mutex_t mu;
    pthread_cond_t  not_empty, not_full;
    std::deque<T>   q;
    std::deque<size_t> w;
    size_t          cap, maxw, curw;
    bool            closed, cancelled, clean_close;
 // seconds blocked
    BQ(size_t c, size_t mw = (size_t)-1) : cap(c), maxw(mw), curw(0), closed(false), cancelled(false), clean_close(false)  {
        pthread_mutex_init(&mu, 0); pthread_cond_init(&not_empty, 0); pthread_cond_init(&not_full, 0);
    }
    ~BQ() { pthread_cond_destroy(&not_empty); pthread_cond_destroy(&not_full); pthread_mutex_destroy(&mu); }
    bool full(size_t add) { return q.size() >= cap || (!q.empty() && curw + add > maxw); }
    /* false: cancelled, the item was NOT queued (caller keeps ownership) */
    bool push(const T &v, size_t wt = 0
              ) {
        pthread_mutex_lock(&mu);
        if (!cancelled && full(wt)) {
            while (!cancelled && full(wt)) pthread_cond_wait(&not_full, &mu);
        }
        if (cancelled) { pthread_mutex_unlock(&mu); return false; }
        q.push_back(v); w.push_back(wt); curw += wt;
        pthread_cond_signal(&not_empty);
        pthread_mutex_unlock(&mu);
        return true;
    }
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
#ifdef NUBWA_SRA
        const bool waited = q.empty() && !closed;
#endif
        if (q.empty() && !closed) {
            while (q.empty() && !closed) pthread_cond_wait(&not_empty, &mu);
        }
        bool ok = !q.empty();
        if (ok) {
            v = q.front();
            q.pop_front();
            curw -= w.front();
            w.pop_front();
            if (state) *state = {q.size(), closed, cancelled, clean_close};
#ifdef NUBWA_SRA
            if (state) state->waited = waited;
#endif
            pthread_cond_broadcast(&not_full);
        }
        pthread_mutex_unlock(&mu);
        return ok;
    }
};

struct Stream {
    void *ks;
    int copy_comment;
#ifdef BWAOPT_FAST_INPUT
    int fd = -1, threads = 0;
#endif
#ifdef BWAOPT_BAM
    RunTrace *run_trace = nullptr;
    int mate = 1;
#endif
#ifdef BWAOPT_PACKED_RECORDS_ENABLED
    bool packed = false;
#endif
    Gate *gate;
    BQ<Block*> q;
    pthread_t th; bool started;
  // parser wall service and CPU time, s
    // consumer side
    Block *cur; size_t idx; bool ended, clean_end;
    Stream(void *k, int cc, Gate *g) : ks(k), copy_comment(cc), gate(g), q(PIPEIO_QBLOCKS, PIPEIO_Q_BYTES), started(false) , cur(0), idx(0), ended(false), clean_end(false) {}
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
    thread_report::Scope report("parse");
    arena_retain::thread_arena();
    s->gate->wait();
    auto *parser = static_cast<kseq_t *>(s->ks);
#ifdef BWAOPT_FAST_INPUT
    FastqInput fast_input(s->fd, s->threads);
    if (fast_input) {
        parser->f->read_context = &fast_input;
        parser->f->read = FastqInput::refill;
    }
#endif
#ifdef BWAOPT_BAM
    int64_t block = 0;
    RunStage decode(s->run_trace, "decode", true, block, s->mate);
#endif
    Block *b = new Block(); b->v.reserve(PIPEIO_BLOCK);
    Ev e;
    bool run = true;
    while (run) {
        memset(&e, 0, sizeof(e));
#ifdef BWAOPT_PACKED_FASTQ
        if (s->packed)
            e.rc = bseq_read_one_packed(s->ks, &e.r, s->copy_comment, e.packed, packed_owner::force_fallback());
        else
#endif
        e.rc = bseq_read_one(s->ks, &e.r, s->copy_comment);
        if (e.rc >= 0)
            b->bytes += (e.r.name ? strlen(e.r.name) : 0) + (e.r.comment ? strlen(e.r.comment) : 0) + 2 * (size_t) e.r.l_seq + 64;
        else if (e.rc == -1) {
            // Only the parser thread touches this gzip stream until it joins.
            gzFile input = parser->f->f;
            int status;
            gzerror(input, &status);
            e.clean_eof = gzeof(input) && (status == Z_OK || status == Z_STREAM_END);
#ifdef BWAOPT_FAST_INPUT
            e.clean_eof |= fast_input.clean_eof();
#endif
            run = false;
        } else if (parser->strict) {
            run = false;
        }
        b->v.push_back(e);
        if (!run || b->v.size() >= PIPEIO_BLOCK || b->bytes >= PIPEIO_BLOCK_BYTES) {
#ifdef BWAOPT_BAM
            decode.finish();
#endif
            size_t wt = b->bytes;
            const bool queued = s->q.push(b, wt);
            if (!queued) { free_block(b); b = 0; break; }   // cancelled
            b = 0;
            if (!run) {
                if (e.rc != -1) s->q.close();
                break;
            }
#ifdef BWAOPT_BAM
            decode.begin(++block);
#endif
            b = new Block(); b->v.reserve(PIPEIO_BLOCK);
        }
    }
    free_block(b);
#ifdef BWAOPT_FAST_INPUT
    parser->f->read = nullptr;
    parser->f->read_context = nullptr;
#endif
    s->q.close();
    return 0;
}

/* Exact-read table builder (BWAOPT_EXACT_TABLE_BUILD): the job's reads in
   place of the parsed input file, as records of the same form. */
void *table_read_thread(void *arg)
{
    Stream *s = (Stream*) arg;
    thread_report::Scope report("parse");
    arena_retain::thread_arena();
    s->gate->wait();
#ifdef BWAOPT_PACKED_RECORDS_ENABLED
    const bool packed = s->packed;
#else
    const bool packed = false;
#endif
    Block *b = new Block(); b->v.reserve(PIPEIO_BLOCK);
    const auto push = [&]() {
        const size_t wt = b->bytes;
        const bool queued = s->q.push(b, wt);
        if (!queued) free_block(b);   // cancelled
        b = 0;
        return queued;
    };
    const bool complete = exact_table_build::builder().generate(
        [&](const char *name, size_t name_size, const char *seq, size_t length) {
            Ev e;
            memset(&e, 0, sizeof(e));
            if (packed) {
                // One allocation starting at the name, as in the packed FASTQ path.
                char *storage = static_cast<char *>(malloc(name_size + length + 2));
                if (!storage) fail_alignment_io("out of memory generating table reads", ENOMEM);
                e.r.name = storage;
                e.r.seq = storage + name_size + 1;
#ifdef BWAOPT_PACKED_RECORDS_ENABLED
                e.packed = true;
#endif
            } else {
                e.r.name = static_cast<char *>(malloc(name_size + 1));
                e.r.seq = static_cast<char *>(malloc(length + 1));
                if (!e.r.name || !e.r.seq) fail_alignment_io("out of memory generating table reads", ENOMEM);
            }
            memcpy(e.r.name, name, name_size);
            e.r.name[name_size] = 0;
            memcpy(e.r.seq, seq, length);
            e.r.seq[length] = 0;
            e.r.l_seq = int(length);
            b->bytes += name_size + 2 * length + 64;
            b->v.push_back(e);
            if (b->v.size() >= PIPEIO_BLOCK || b->bytes >= PIPEIO_BLOCK_BYTES) {
                if (!push()) return false;
                b = new Block(); b->v.reserve(PIPEIO_BLOCK);
            }
            return true;
        });
    if (b) {
        Ev e;
        memset(&e, 0, sizeof(e));
        e.rc = -1;
        e.clean_eof = complete;
        b->v.push_back(e);
        push();
    }
    s->q.close();
    return 0;
}

/* live-batch token counter */
struct Tokens {
    pthread_mutex_t mu; pthread_cond_t cv; int n;
    Tokens(int k) : n(k)  { pthread_mutex_init(&mu, 0); pthread_cond_init(&cv, 0); }
    ~Tokens() { pthread_cond_destroy(&cv); pthread_mutex_destroy(&mu); }
    void acquire() {
        pthread_mutex_lock(&mu);
        if (n == 0) {  while (n == 0) pthread_cond_wait(&cv, &mu);  }
        --n; pthread_mutex_unlock(&mu);
    }
    void release() { pthread_mutex_lock(&mu); ++n; pthread_cond_signal(&cv); pthread_mutex_unlock(&mu); }
};

/* Batch entry arrays (seqs) are kept for later batches instead of being freed.
 * They are tens of MB, so the allocator would return them to the kernel on
 * free and fault their pages in again for every batch. A recycled array keeps
 * its capacity; the batcher overwrites entries [0, n) before any use, and the
 * owner bitmap after the entries is cleared. */
struct SeqsRecycler {
    pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
    std::vector<std::pair<bseq1_t *, int64_t>> spare;
    ~SeqsRecycler() { for (auto &a : spare) free(a.first); }
    bseq1_t *take(int64_t &capacity) {
        pthread_mutex_lock(&mu);
        bseq1_t *seqs = nullptr;
        capacity = 0;
        if (!spare.empty()) {
            seqs = spare.back().first;
            capacity = spare.back().second;
            spare.pop_back();
        }
        pthread_mutex_unlock(&mu);
        return seqs;
    }
    void give(bseq1_t *seqs, int64_t capacity) {
        if (!seqs) return;
        pthread_mutex_lock(&mu);
        bool kept = false;
        if (capacity > 0 && spare.size() < PIPEIO_MAX_LIVE + 1) {
            try { spare.emplace_back(seqs, capacity); kept = true; }
            catch (const std::bad_alloc &) {}
        }
        pthread_mutex_unlock(&mu);
        if (!kept) free(seqs);
    }
};

struct Ctx {
    ktp_aux_t *aux;
    Stream *s1, *s2;
    BQ<ComputeEvent> *to_compute;
    BQ<Packet*> *to_write;
    int prefix_limit;
    Tokens *tokens;
    Gate *gate;
    int64_t nbatches_read;  // batches handed to compute, in output order
    MemPool *pool;          // persistent pool: batches are streamed into it block by block
    int64_t processed;      // reads in earlier batches (the batcher's copy of aux->n_processed)
#ifdef NUBWA_SRA
    bool source_failed;
#endif
   // service time / blocked on parsers+tokens
    int64_t nbatches;
    SeqsRecycler *recycler;
};

static bool valid_final_pairs(const ktp_data_t &batch)
{
    for (int i = 0; i < batch.n_seqs; i += 2) {
        const auto &a = batch.seqs[i], &b = batch.seqs[i + 1];
        if (a.l_seq <= 0 || b.l_seq <= 0 || strcmp(a.name, b.name) != 0) return false;
    }
    return true;
}

static bool next_records(Ctx &ctx, Ev &first, Ev &second, bool &input_ok)
{
#ifdef NUBWA_SRA
    if (ctx.aux->read_source) {
        bseq1_t mates[2];
        try {
            if (!ctx.aux->read_source->next_pair(mates)) return false;
        } catch (const std::exception &e) {
            fprintf(stderr, "[E::SRA] %s\n", e.what());
            ctx.source_failed = true;
            return false;
        }
        first.r = mates[0]; first.packed = true;
        second.r = mates[1]; second.packed = true;
        return true;
    }
#endif
    ctx.s1->next(&first);
    if (first.rc < 0) {
        if (first.rc != -1) input_ok = false;
        return false;
    }
    if (ctx.s2) {
        ctx.s2->next(&second);
        if (second.rc < 0) {
            input_ok = false;
            fprintf(stderr, "[W::bseq_read_orig] the 2nd file has fewer sequences.\n");
            free_rec(first);
            return false;
        }
    }
    return true;
}

static bool option_enabled()
{
    return env_default_on("BWAOPT_FIRST_BWT") && bwa_verbose < 4;
}

static bool allow_snapshot(int published)
{
    return true;
}


void *batcher_thread(void *arg)
{
    Ctx *c = (Ctx*) arg;
    thread_report::Scope report("batch");
    arena_retain::thread_arena();
    ktp_aux_t *aux = c->aux;
    c->gate->wait();
    // Stock runs two pipeline workers; each empty read result (seqs == 0, which also
    // happens after a malformed record at the start of a batch) retires one worker, and the
    // pipeline ends when both are retired. Reproduce that: stop after PIPEIO_STOCK_WORKERS
    // empty results, keep reading after fewer.
    int empties = 0;
    bool input_ok = true;
    int divisor = c->prefix_limit ? 16 : 1;
    int published = 0;
    int offers = 0;
    const bool paired_source = c->s2 != nullptr
#ifdef NUBWA_SRA
        || aux->read_source
#endif
        ;
#ifdef BWAOPT_PACKED_RECORDS_ENABLED
    const bool packed = c->s1->packed
#ifdef NUBWA_SRA
        || aux->read_source
#endif
        ;
#endif
#ifdef BWAOPT_BAM
    int64_t batch = 0;
#endif
    for (;;) {
        c->tokens->acquire();
#ifdef BWAOPT_BAM
        RunStage batcher(aux->run_trace, "batch", true, batch++);
#endif
        uint64_t tim = __rdtsc();

        int64_t size = 0, n = 0, m = 0;
        bseq1_t *seqs = c->recycler->take(m);
#ifdef BWAOPT_PACKED_RECORDS_ENABLED
        if (seqs && packed) memset(packed_owner::bitmap(seqs, m), 0, packed_owner::bitmap_bytes(m));
#endif
        Ev e1, e2;
        // Pool: every complete BATCH_SIZE block of this batch is published as
        // soon as it is appended. Reads keep their final ids and are never
        // removed, and the boundary rule below runs after appending, so the
        // published blocks are exactly the first blocks of the finished batch.
        MemPoolJob *job = nullptr;
        while (next_records(*c, e1, e2, input_ok)) {
            if (n + 2 > m) {
#ifdef BWAOPT_PACKED_RECORDS_ENABLED
                if (packed) packed_owner::grow(seqs, m, n);
                else
#endif
                {
                    m = m ? m << 1 : 256;
                    auto *grown = static_cast<bseq1_t *>(realloc(seqs, m * sizeof(bseq1_t)));
                    if (!grown) fail_alignment_io("out of memory growing FASTQ batch", ENOMEM);
                    seqs = grown;
                }
            }
#ifdef BWAOPT_PACKED_RECORDS_ENABLED
            auto *owners = packed ? packed_owner::bitmap(seqs, m) : nullptr;
            append(seqs, n, size, e1, owners);
            if (paired_source) append(seqs, n, size, e2, owners);
#else
            e1.r.id = n; seqs[n++] = e1.r; size += e1.r.l_seq;
            if (paired_source) { e2.r.id = n; seqs[n++] = e2.r; size += e2.r.l_seq; }
#endif
            if (size >= aux->task_size && (n & 1) == 0) break;
            if (c->pool && n % BATCH_SIZE == 0) {
                if (!job) job = mem_pool_open(c->pool, aux->opt, c->nbatches_read, c->processed);
                mem_pool_stream(c->pool, job, seqs, int(n));
            }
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
                        memcpy(copy, seqs + published, size_t(count) * sizeof(*copy));
                        if (c->to_compute->offer_prefix(ComputeEvent(copy, published, int(count)))) {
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
        tprof[READ_IO][0] += __rdtsc() - tim;

        fprintf(stderr, "[0000] read_chunk: %ld, work_chunk_size: %ld, nseq: %d\n",
                aux->task_size, size, (int) n);
        if (n == 0) {
            c->recycler->give(seqs, m);
            c->tokens->release();
#ifdef NUBWA_SRA
            if (c->source_failed) break;
#endif
            if (++empties >= PIPEIO_STOCK_WORKERS) break;
            continue;
        }
        {
            int64_t sz = 0;
            for (int i = 0; i < n; ++i) sz += seqs[i].l_seq;
            fprintf(stderr, "\t[0000][ M::%s] read %d sequences (%ld bp)...\n", "kt_pipeline", (int) n, (long) sz);
        }
        auto *packet = static_cast<Packet *>(calloc(1, sizeof(Packet)));
#ifdef BWAOPT_PACKED_RECORDS_ENABLED
        if (!packet) packed_owner::allocation_failure();
        packet->owners = packed ? packed_owner::bitmap(seqs, m) : nullptr;
#endif
        auto *d = packet_data(packet);
        d->n_seqs = (int) n;
        d->seqs = seqs;
        d->seqs_capacity = m;
        if (c->pool && !job) job = mem_pool_open(c->pool, aux->opt, c->nbatches_read, c->processed);
        d->job = job;
        ++c->nbatches_read;
        c->processed += n;
        divisor = 1;
        c->to_compute->push(ComputeEvent(packet));
#ifdef NUBWA_SRA
        if (c->source_failed) break;
#endif
    }
    // release parsers that may be blocked on full queues (e.g. unequal mate counts)
    c->s1->q.cancel();
    if (c->s2) c->s2->q.cancel();
    // This is the sole compute-queue publisher. It performs no push after
    // closing and publishes the input verdict under the same queue lock.
    bool clean = input_ok && c->s1->clean_end && (!c->s2 || c->s2->clean_end);
#ifdef NUBWA_SRA
    clean = clean || (aux->read_source && !c->source_failed);
#endif
#ifdef BWAOPT_BAM
    if (aux->bam) aux->bam_input_failed = !clean;
#endif
    c->to_compute->close(clean);
    return 0;
}

static void free_reads(Packet *packet, int begin, int end)
{
    auto *d = packet_data(packet);
#ifdef BWAOPT_PACKED_RECORDS_ENABLED
    if (packet->owners) {
        for (int i = begin; i < end; ++i)
            packed_owner::release(d->seqs[i], packed_owner::marked(packet->owners, i));
        return;
    }
#endif
    for (int i = begin; i < end; ++i) {
        free(d->seqs[i].name); free(d->seqs[i].comment);
        free(d->seqs[i].seq); free(d->seqs[i].qual);
        free(d->seqs[i].sam);
    }
}

/* One pool batch, block by block in block order, each as soon as its SAM stage
 * has finished. The text of a block is the stock text of its reads, so the
 * output is the stock concatenation. With the sorter's arenas, blocks are
 * retained in read order; once a block needs the fallback path, the rest of
 * the batch goes through finish_batch after its last SAM block, when no SAM
 * block runs (the next batch's SAM waits for this batch to be written). */
template <class Write>
static void write_pool_batch(Ctx &c, Packet *packet, char *buf, size_t &used, const Write &write)
{
    auto *d = packet_data(packet);
    MemPoolJob *job = d->job;
    const int nblk = mem_pool_blocks(job);
#ifdef BWAOPT_BAM
    BamOutput *bam = c.aux->bam;
#endif
#ifdef BWAOPT_BAM_SORT
    BamSorter *sorter = c.aux->opt->bam_sorter;
    bool collected = false, per_block = true;
#endif
    for (int k = 0; k < nblk; ++k) {
        mem_pool_wait_block(c.pool, job, k);
        const int begin = k * BATCH_SIZE, end = std::min(d->n_seqs, begin + BATCH_SIZE);
#ifdef BWAOPT_BAM_SORT
        // SAM workers chose the arena path at the start of each block; the
        // choice is fixed for the batch once its first block has run.
        if (k == 0) collected = sorter && sorter->collects_blocks();
        if (collected && per_block && !sorter->commit_block(d->seqs[begin])) {
            per_block = false;
            mem_pool_wait_all(c.pool, job);
            sorter->finish_batch(d->seqs + begin, size_t(d->n_seqs - begin), BATCH_SIZE);
        }
#endif
#ifdef BWAOPT_BAM
        if (bam) {
            for (int i = begin; i < end; ++i)
                if (const char *s = d->seqs[i].sam) bam_write_read(*bam, s);
        } else
#endif
        for (int i = begin; i < end && !c.aux->output_failed; ++i) {
            const char *s = d->seqs[i].sam;
            if (!s) continue;
            size_t l = strlen(s);
            if (l > WBUF_SZ - used) {
                if (used) { write(buf, used); used = 0; }
                if (l > WBUF_SZ) { write(s, l); continue; }
            }
            memcpy(buf + used, s, l); used += l;
        }
        free_reads(packet, begin, end);
    }
    if (used) { write(buf, used); used = 0; }
    mem_pool_release(c.pool, job);
}

void *writer_thread(void *arg)
{
    Ctx *c = (Ctx*) arg;
    thread_report::Scope report("write");
    arena_retain::thread_arena();
    FILE *fp = c->aux->fp;
    c->gate->wait();
#ifdef BWAOPT_BAM
    BamOutput *bam = c->aux->bam;
    char *buf = bam ? nullptr : (char*) malloc(WBUF_SZ);
    int64_t batch = 0;
#else
    char *buf = (char*) malloc(WBUF_SZ);
#endif
#ifdef BWAOPT_BAM
    if (!bam && !buf)
#else
    if (!buf)
#endif
        fail_alignment_io("out of memory allocating SAM writer buffer", ENOMEM);
    size_t used = 0;
    const auto write = [&](const char *data, size_t size) {
        if (!c->aux->output_failed && fwrite(data, 1, size, fp) != size)
            c->aux->output_failed = true;
    };
    Packet *packet;
    for (;;) {
        if (!c->to_write->pop(packet)) break;
#ifdef BWAOPT_BAM
        RunStage encode(c->aux->run_trace, "encode", true, batch++);
#endif
        const auto *d = packet_data(packet);
        uint64_t tim = __rdtsc();
        if (d->job) {
            write_pool_batch(*c, packet, buf, used, write);
            c->recycler->give(d->seqs, d->seqs_capacity);
            free(packet);
            tprof[SAM_IO][0] += __rdtsc() - tim;
            mem_out_batch_written();
            c->tokens->release();
            continue;
        }
#ifdef BWAOPT_BAM
        if (bam) {
            for (int i = 0; i < d->n_seqs; ++i) {
                const char *s = d->seqs[i].sam;
                if (s) bam_write_read(*bam, s);
            }
        } else
#endif
        for (int i = 0; i < d->n_seqs && !c->aux->output_failed; ++i) {
            const char *s = d->seqs[i].sam;
            if (!s) continue;
            size_t l = strlen(s);
            if (l > WBUF_SZ - used) {
                if (used) { write(buf, used); used = 0; }
                if (l > WBUF_SZ) { write(s, l); continue; }
            }
            memcpy(buf + used, s, l); used += l;
        }
        if (used) { write(buf, used); used = 0; }
#ifdef BWAOPT_PACKED_RECORDS_ENABLED
        if (packet->owners) {
            for (int i = 0; i < d->n_seqs; ++i)
                packed_owner::release(d->seqs[i], packed_owner::marked(packet->owners, i));
        } else
#endif
        {
            for (int i = 0; i < d->n_seqs; ++i) {
                free(d->seqs[i].name); free(d->seqs[i].comment);
                free(d->seqs[i].seq); free(d->seqs[i].qual);
                free(d->seqs[i].sam);
            }
        }
        c->recycler->give(d->seqs, d->seqs_capacity);
        free(packet);
        tprof[SAM_IO][0] += __rdtsc() - tim;
        mem_out_batch_written();
        c->tokens->release();
    }
    if (fflush(fp) != 0) c->aux->output_failed = true;
    free(buf);
    return 0;
}

} // namespace


bool exact_table_keeps_index();   // bwamem.cpp

/* The final batch is in the pool. Its BWT blocks are the last readers of the
 * FM checkpoints and its ALN blocks the last readers of the expanded reference;
 * the SAM stage reads neither, except while an exact-read table may seed reads
 * again there (exact_table_resolve), whose seeding may read the expanded
 * reference through the cross-witness binding. release_checkpoints keeps the
 * checkpoints in that case, and the reference stays too. */
static void release_after_final(MemPool *pool, worker_t &w, teardown::ExpandedReference &reference)
{
    mem_pool_wait_bwt(pool);
    w.fmi->release_checkpoints(true);
    mem_pool_wait_aln(pool);
    if (reference.view() && !exact_table_keeps_index()) {
        assert(reference.view() == w.ref_string);
        w.ref_string = nullptr;
        reference.release();
    }
}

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

/* Returns 0 on success or 2 for an SRA decode failure. */
int pipeio_run(ktp_aux_t *aux, mem_opt_t *opt, worker_t &w, teardown::ExpandedReference &reference,
               const int *in_fds
               , bool named_inputs
               )
{
    const uint64_t run_start_ns = teardown::monotonic_ns();
    Gate gate;
    Stream s1(aux->ks, aux->copy_comment, &gate);
    Stream *s2 = aux->ks2 ? new Stream(aux->ks2, aux->copy_comment, &gate) : 0;
#ifdef BWAOPT_FAST_INPUT
    s1.fd = in_fds[0];
    s1.threads = opt->n_threads;
    if (s2) {
        s2->fd = in_fds[1];
        s2->threads = opt->n_threads;
    }
#endif
#ifdef BWAOPT_BAM
    s1.run_trace = aux->run_trace;
    if (s2) {
        s2->run_trace = aux->run_trace;
        s2->mate = 2;
    }
#endif
#ifdef BWAOPT_PACKED_FASTQ
    s1.packed = env_default_on("BWAOPT_PACKED_FASTQ");
    if (s2) s2->packed = s1.packed;
#endif
    const bool sra =
#ifdef NUBWA_SRA
        aux->read_source != nullptr;
#else
        false;
#endif
    const bool paired = (s2 || sra) && (opt->flag & MEM_F_PE) && !(opt->flag & MEM_F_SMARTPE);
    // Persistent pool, unless smart pairing splits batches into two calls or
    // the run adapts the worker count per batch (BWAOPT_POOL=0: per-stage threads).
    bool use_pool = !(opt->flag & MEM_F_SMARTPE);
#ifdef BWAOPT_BAM
    use_pool = use_pool && !(aux->run_trace && aux->run_trace->adaptive);
#endif
    MemPool *pool = use_pool ? mem_pool_create(w) : nullptr;
    const bool enabled = !pool && paired && named_inputs && aux->task_size > 0 && w.nreads >= BATCH_SIZE && option_enabled();
    const size_t capacity = enabled ? std::min(size_t(w.nreads), prefix_budget / sizeof(bseq1_t)) : 0;
    const int prefix_limit = int((capacity / BATCH_SIZE) * BATCH_SIZE);
    // Preserve the whole-packet live limit. At most four extra notices fit
    // before the first packet and do not consume a packet token.
    BQ<ComputeEvent> toc(PIPEIO_MAX_LIVE + (prefix_limit ? prefix_stripes : 0));
    BQ<Packet*> tow(PIPEIO_MAX_LIVE + 1);
    Tokens tokens(PIPEIO_MAX_LIVE);
    SeqsRecycler recycler;
    Ctx c; memset((void*)&c, 0, sizeof(c));
    c.recycler = &recycler;
    c.aux = aux; c.s1 = &s1; c.s2 = s2; c.to_compute = &toc; c.to_write = &tow; c.tokens = &tokens; c.gate = &gate;
    c.pool = pool;
    c.processed = aux->n_processed;
    c.prefix_limit = prefix_limit;
    first_bwt::Progress prefix;

    pthread_t tb, tw;
    const auto start = [](pthread_t &thread, void *(*entry)(void *), void *arg) {
        if (const int error = pthread_create(&thread, nullptr, entry, arg))
            fail_alignment_io("could not start I/O worker", error);
    };
    const auto join = [](pthread_t thread) {
        if (const int error = pthread_join(thread, nullptr))
            fail_alignment_io("could not join I/O worker", error);
    };
    if (!sra) {
        start(s1.th, exact_table_build::builder().active() ? table_read_thread : stream_thread, &s1);
        s1.started = true;
    }
    if (s2) start(s2->th, stream_thread, s2);
    start(tb, batcher_thread, &c);
    start(tw, writer_thread, &c);
    if (pool) {
        // The pool keeps chains, seeds and regions per block. The whole-batch
        // arrays of the per-stage path are not used from here on, and their address
        // space would count against RLIMIT_AS.
        free(w.regs); free(w.chain_ar); free(w.seedBuf);
        w.regs = nullptr; w.chain_ar = nullptr; w.seedBuf = nullptr;
    }
    gate.open();

    const bool overlap = paired && teardown::overlap_enabled();
#ifdef NUBWA_SRA
    int64_t sra_input_waits = 0;
#endif
    ComputeEvent event;
    for (;;) {
        AfterPop ready{};
#ifdef BWAOPT_BAM
        RunStage align_wait(aux->run_trace, "align_wait", false, c.nbatches);
#endif
        if (!toc.pop(event, overlap || sra ? &ready : nullptr)) break;
#ifdef BWAOPT_BAM
        align_wait.finish();
#endif
        if (event.count) {
            assert(c.nbatches == 0);
            first_bwt::seed_prefix(w, opt, aux->n_processed, event.snapshot, event.begin, event.count, prefix);
            free(event.snapshot);
            continue;
        }
        Packet *packet = event.packet;
#ifdef NUBWA_SRA
        if (sra && c.nbatches > 0 && ready.waited) ++sra_input_waits;
#endif
        auto *d = packet_data(packet);
        const bool final = paired && d->n_seqs > 0 && (d->n_seqs & 1) == 0 && ready.final();
        const bool valid_pairs = final && valid_final_pairs(*d);
        const bool armed = valid_pairs && overlap;
        if (c.pool) {
            // Same opt, n_processed and pes0 as the stock step 1 for this batch.
            mem_pool_close(c.pool, d->job, d->seqs, d->n_seqs, aux->n_processed, aux->pes0);
            aux->n_processed += d->n_seqs;
            c.nbatches++;
            tow.push(packet);
            if (armed) release_after_final(c.pool, w, reference);
            continue;
        }
        {
            auto *first = c.nbatches == 0 && prefix.reads ? &prefix : nullptr;
            d = kt_pipeline(aux, 1, d, opt, w, armed ? &reference : nullptr, first);
#ifdef BWAOPT_PACKED_RECORDS_ENABLED
            if (d != &packet->data) std::abort();
#else
            packet = d;
#endif
        }
        c.nbatches++;
        tow.push(packet);
    }
    tow.close();
    const uint64_t closed_ns = teardown::monotonic_ns();
    join(tb);
    join(tw);
    const uint64_t writer_ns = teardown::monotonic_ns();
    mem_pool_destroy(c.pool);
    const uint64_t pool_ns = teardown::monotonic_ns();
    if (s1.started) join(s1.th);
    if (s2) join(s2->th);
    thread_report::finish("main");
    if (thread_report::enabled())
        fprintf(stderr, "[PIPE-TIME] start to last batch handed to the writer %.3f s, writer joined %.3f s, "
                "pool destroyed %.3f s, parsers joined %.3f s\n", (closed_ns - run_start_ns) * 1e-9,
                (writer_ns - closed_ns) * 1e-9, (pool_ns - writer_ns) * 1e-9,
                (teardown::monotonic_ns() - pool_ns) * 1e-9);
    s1.drain(); if (s2) s2->drain();
#ifdef NUBWA_SRA
    if (sra)
        fprintf(stderr, "[SRA] batches=%lld steady_state_input_waits=%lld\n",
                (long long)c.nbatches, (long long)sra_input_waits);
#endif
    delete s2;
#ifdef NUBWA_SRA
    if (c.source_failed) return 2;
#endif
    return 0;
}
