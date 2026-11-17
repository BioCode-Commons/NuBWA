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
 * At most PIPEIO_MAX_LIVE batches are alive at any time (stock: 3).
 * Enable with the default build; BWA_IO_STOCK=1 or stdin input selects the
 * original two-thread pipeline.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <pthread.h>
#include <deque>
#include <vector>
#include "fastmap.h"
#include "profiling.h"

extern ktp_data_t *kt_pipeline(void *shared, int step, void *data, mem_opt_t *opt, worker_t &w);

#define PIPEIO_MAX_LIVE 3
#define PIPEIO_BLOCK    2048
#define PIPEIO_QBLOCKS  6
#define WBUF_SZ         (8u << 20)

static inline double now_s()
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

namespace {

typedef std::vector<bseq1_t> Block;

/* Bounded blocking queue. */
template <class T> struct BQ {
    pthread_mutex_t mu;
    pthread_cond_t  not_empty, not_full;
    std::deque<T>   q;
    size_t          cap;
    bool            closed;
    double          wait_push, wait_pop;   // seconds blocked
    BQ(size_t c) : cap(c), closed(false), wait_push(0), wait_pop(0) {
        pthread_mutex_init(&mu, 0); pthread_cond_init(&not_empty, 0); pthread_cond_init(&not_full, 0);
    }
    void push(const T &v) {
        pthread_mutex_lock(&mu);
        if (q.size() >= cap) {
            double t = now_s();
            while (q.size() >= cap) pthread_cond_wait(&not_full, &mu);
            wait_push += now_s() - t;
        }
        q.push_back(v);
        pthread_cond_signal(&not_empty);
        pthread_mutex_unlock(&mu);
    }
    void close() {
        pthread_mutex_lock(&mu); closed = true;
        pthread_cond_broadcast(&not_empty); pthread_mutex_unlock(&mu);
    }
    bool pop(T &v) {   // false when closed and drained
        pthread_mutex_lock(&mu);
        if (q.empty() && !closed) {
            double t = now_s();
            while (q.empty() && !closed) pthread_cond_wait(&not_empty, &mu);
            wait_pop += now_s() - t;
        }
        bool ok = !q.empty();
        if (ok) { v = q.front(); q.pop_front(); pthread_cond_signal(&not_full); }
        pthread_mutex_unlock(&mu);
        return ok;
    }
};

struct Stream {
    void *ks;
    int copy_comment;
    BQ<Block*> q;
    pthread_t th;
    double busy;           // total thread wall time (inflate+parse), s
    // consumer side
    Block *cur; size_t idx;
    Stream(void *k, int cc) : ks(k), copy_comment(cc), q(PIPEIO_QBLOCKS), busy(0), cur(0), idx(0) {}
    bool next(bseq1_t *out) {
        for (;;) {
            if (cur && idx < cur->size()) { *out = (*cur)[idx++]; return true; }
            delete cur; cur = 0; idx = 0;
            if (!q.pop(cur)) return false;
        }
    }
};

void *stream_thread(void *arg)
{
    Stream *s = (Stream*) arg;
    double t0 = now_s();
    Block *b = new Block(); b->reserve(PIPEIO_BLOCK);
    bseq1_t r;
    while (bseq_read_one(s->ks, &r, s->copy_comment) >= 0) {
        b->push_back(r);
        if (b->size() >= PIPEIO_BLOCK) {
            s->busy = now_s() - t0;
            s->q.push(b);
            b = new Block(); b->reserve(PIPEIO_BLOCK);
        }
    }
    if (!b->empty()) s->q.push(b); else delete b;
    s->busy = now_s() - t0 - s->q.wait_push;
    s->q.close();
    return 0;
}

/* live-batch token counter */
struct Tokens {
    pthread_mutex_t mu; pthread_cond_t cv; int n; double waited;
    Tokens(int k) : n(k), waited(0) { pthread_mutex_init(&mu, 0); pthread_cond_init(&cv, 0); }
    void acquire() {
        pthread_mutex_lock(&mu);
        if (n == 0) { double t = now_s(); while (n == 0) pthread_cond_wait(&cv, &mu); waited += now_s() - t; }
        --n; pthread_mutex_unlock(&mu);
    }
    void release() { pthread_mutex_lock(&mu); ++n; pthread_cond_signal(&cv); pthread_mutex_unlock(&mu); }
};

struct Ctx {
    ktp_aux_t *aux;
    Stream *s1, *s2;
    BQ<ktp_data_t*> *to_compute, *to_write;
    Tokens *tokens;
    double batcher_busy, batcher_wait;   // service time / blocked on parsers+tokens
    double writer_busy, writer_wait;
    double write_only, free_only;
    int64_t nbatches;
};

void *batcher_thread(void *arg)
{
    Ctx *c = (Ctx*) arg;
    ktp_aux_t *aux = c->aux;
    for (;;) {
        double tw = now_s();
        c->tokens->acquire();
        double t0 = now_s();
        c->batcher_wait += t0 - tw;
        uint64_t tim = __rdtsc();

        int64_t size = 0, n = 0, m = 0;
        bseq1_t *seqs = 0, r1, r2;
        double blocked0 = c->s1->q.wait_pop + (c->s2 ? c->s2->q.wait_pop : 0);
        while (c->s1->next(&r1)) {
            if (c->s2 && !c->s2->next(&r2)) {
                fprintf(stderr, "[W::%s] the 2nd file has fewer sequences.\n", "bseq_read_orig");
                free(r1.name); free(r1.comment); free(r1.seq); free(r1.qual);
                break;
            }
            if (n + 2 > m) { m = m ? m << 1 : 256; seqs = (bseq1_t*) realloc(seqs, m * sizeof(bseq1_t)); }
            r1.id = n; seqs[n++] = r1; size += r1.l_seq;
            if (c->s2) { r2.id = n; seqs[n++] = r2; size += r2.l_seq; }
            if (size >= aux->task_size && (n & 1) == 0) break;
        }
        if (size == 0) {
            bseq1_t tmp;
            if (c->s2 && c->s2->next(&tmp)) {
                fprintf(stderr, "[W::%s] the 1st file has fewer sequences.\n", "bseq_read_orig");
                free(tmp.name); free(tmp.comment); free(tmp.seq); free(tmp.qual);
            }
        }
        double blocked = c->s1->q.wait_pop + (c->s2 ? c->s2->q.wait_pop : 0) - blocked0;
        double t1 = now_s();
        c->batcher_busy += (t1 - t0) - blocked;
        c->batcher_wait += blocked;
        tprof[READ_IO][0] += __rdtsc() - tim;

        fprintf(stderr, "[0000] read_chunk: %ld, work_chunk_size: %ld, nseq: %d\n",
                aux->task_size, size, (int) n);
        if (seqs == 0) { c->tokens->release(); break; }
        {
            int64_t sz = 0;
            for (int i = 0; i < n; ++i) sz += seqs[i].l_seq;
            fprintf(stderr, "\t[0000][ M::%s] read %d sequences (%ld bp)...\n", "kt_pipeline", (int) n, (long) sz);
        }
        ktp_data_t *d = (ktp_data_t*) calloc(1, sizeof(ktp_data_t));
        d->n_seqs = (int) n; d->seqs = seqs;
        c->to_compute->push(d);
    }
    c->to_compute->close();
    return 0;
}

void *writer_thread(void *arg)
{
    Ctx *c = (Ctx*) arg;
    FILE *fp = c->aux->fp;
    char *buf = (char*) malloc(WBUF_SZ);
    size_t used = 0;
    ktp_data_t *d;
    for (;;) {
        double tw = now_s();
        if (!c->to_write->pop(d)) break;
        double t0 = now_s();
        c->writer_wait += t0 - tw;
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
        double t1 = now_s();
        for (int i = 0; i < d->n_seqs; ++i) {
            free(d->seqs[i].name); free(d->seqs[i].comment);
            free(d->seqs[i].seq); free(d->seqs[i].qual);
            free(d->seqs[i].sam);
        }
        free(d->seqs);
        free(d);
        double t2 = now_s();
        c->write_only += t1 - t0; c->free_only += t2 - t1;
        c->writer_busy += t2 - t0;
        tprof[SAM_IO][0] += __rdtsc() - tim;
        c->tokens->release();
    }
    fflush(fp);
    free(buf);
    return 0;
}

} // namespace

/* Debug/measurement only: align nothing, emit unmapped records. */
static void fake_compute(ktp_data_t *d)
{
    for (int i = 0; i < d->n_seqs; ++i) {
        bseq1_t *s = &d->seqs[i];
        int l = snprintf(0, 0, "%s\t4\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n", s->name, s->seq, s->qual ? s->qual : "*");
        s->sam = (char*) malloc(l + 1);
        snprintf(s->sam, l + 1, "%s\t4\t*\t0\t0\t*\t*\t0\t0\t%s\t%s\n", s->name, s->seq, s->qual ? s->qual : "*");
    }
}

int pipeio_enabled(int no_mt_io, int argc_files, char **files)
{
    if (no_mt_io) return 0;
    const char *e = getenv("BWA_IO_STOCK");
    if (e && *e && *e != '0') return 0;
    for (int i = 0; i < argc_files; ++i)
        if (strcmp(files[i], "-") == 0) return 0;   // keep stock behaviour for stdin
    return 1;
}

int pipeio_run(ktp_aux_t *aux, mem_opt_t *opt, worker_t &w)
{
    const char *sk = getenv("BWAOPT_SKIP_COMPUTE");
    bool skip = sk && *sk && *sk != '0';

    Stream s1(aux->ks, aux->copy_comment);
    Stream *s2 = aux->ks2 ? new Stream(aux->ks2, aux->copy_comment) : 0;
    BQ<ktp_data_t*> toc(PIPEIO_MAX_LIVE), tow(PIPEIO_MAX_LIVE + 1);
    Tokens tokens(PIPEIO_MAX_LIVE);
    Ctx c; memset((void*)&c, 0, sizeof(c));
    c.aux = aux; c.s1 = &s1; c.s2 = s2; c.to_compute = &toc; c.to_write = &tow; c.tokens = &tokens;

    double tstart = now_s();
    pthread_t tb, tw;
    pthread_create(&s1.th, 0, stream_thread, &s1);
    if (s2) pthread_create(&s2->th, 0, stream_thread, s2);
    pthread_create(&tb, 0, batcher_thread, &c);
    pthread_create(&tw, 0, writer_thread, &c);

    double pool_wait = 0, compute_busy = 0;
    ktp_data_t *d;
    for (;;) {
        double t0 = now_s();
        if (!toc.pop(d)) break;
        double t1 = now_s();
        pool_wait += t1 - t0;
        if (skip) {
            fake_compute(d);
            aux->n_processed += d->n_seqs;
        } else {
            d = kt_pipeline(aux, 1, d, opt, w);
        }
        compute_busy += now_s() - t1;
        c.nbatches++;
        tow.push(d);
    }
    tow.close();
    pthread_join(tb, 0);
    pthread_join(tw, 0);
    pthread_join(s1.th, 0);
    if (s2) pthread_join(s2->th, 0);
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
    delete s2;
    return 0;
}
