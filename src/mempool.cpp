/* Persistent worker pool for the pipelined I/O path.
 *
 * Structure
 * - w.nthreads threads are created once per run. Thread i runs every task with
 *   tid = i, so the per-tid scratch (mmc buffers, BSW and kswv objects, SMEM
 *   scratch, BAM worker arenas) has one owner for the whole run.
 * - A job is one batch from the unchanged batcher: the same reads, read ids and
 *   batch boundaries, and the same n_processed, opt and pes0 as the stock
 *   mem_process_seqs call for that batch.
 * - Tasks of a job: BWT(block), then ALN(block) on the same block, both with the
 *   block's own chain array and seed buffer; after every ALN block, PASS(range)
 *   tasks collect insert sizes and check pair names; the thread that finishes the
 *   last PASS computes pes[] and releases SAM(block). Per-block fusion of BWT and
 *   ALN is not used: it measured slower than separate stage runs.
 * - The batcher publishes each complete block of a batch while the batch is
 *   still being read, as soon as the job is admitted. At most two jobs are in
 *   compute (admitted and not finished). A free thread takes, over the admitted
 *   jobs in batch order, the first of: SAM, PASS, BWT, ALN. So the SAM blocks of
 *   batch N run beside the BWT and ALN blocks of batch N+1, and a thread keeps
 *   to one stage of one batch for long runs. Exception: a thread that finishes
 *   a BWT block when no admitted job has an ALN task ready aligns that block
 *   next without going through the claim order (so it may run before pending
 *   SAM, PASS or BWT work; each such hand-on is one ALN task, and an ALN task
 *   never hands on another), and idle threads are not woken for it.
 * - The writer takes a batch's SAM blocks in block order as they finish.
 *
 * Why the output is byte-identical to the stock schedule
 * 1. Blocks. Block k of a job is reads [512k, min(512k + 512, n)) of the batch,
 *    exactly the kt_for block of stock for all three stages, so the SIMD lane
 *    groups inside a block (SMEM interleave, BSW groups, kswv batches in SAM)
 *    see the same reads. A streamed block is published only when complete:
 *    reads are appended to the batch with their final ids and are never removed,
 *    and the batch boundary rule is evaluated after appending, so the first full
 *    blocks of the batch are exactly the published ones. The short final block
 *    is published at close.
 * 2. Kernels. Each task runs the unchanged per-block kernels. In stock, kt_for
 *    moves blocks between threads by work stealing, so a block's result does
 *    not depend on the thread or on the order of blocks: every per-tid object is
 *    scratch, written before it is read within a block, and thread-local state
 *    is either scratch or reset per block or per pair (SMEM scratch, chain sort
 *    scratch, rescue caches reset at every pair, kswv objects keyed by opt).
 *    Thread-local state that lives across stages and batches in the pool is of
 *    the same kinds. The seed buffer size only decides whether a new chain's
 *    first seed slots come from the buffer or from calloc; seed values are the
 *    same, and every use of chain.m is memory management.
 * 3. Streamed entries. BWT and ALN of a streamed block read a copy of the
 *    block's bseq1_t entries; the strings are shared. They never write the
 *    entries (BWT converts the bases to 2-bit in place, in the shared string,
 *    as stock does). SAM always uses the batch's own entries.
 * 4. Insert sizes. PASS(range) collects the pairs of whole blocks; pairs never
 *    cross a block, because blocks start at even read indices. The per-thread
 *    multisets are merged and mem_pestat_finish sorts (or expands) them, so the
 *    four integer multisets and the resulting pes[] equal stock mem_pestat on
 *    the whole batch. It runs only after every ALN block of the job (the job's
 *    completion counter under the pool lock gives the ordering).
 * 5. SAM(N) starts only after every ALN block of batch N and pestat(N), and
 *    after batch N-1 is completely written (the output gate). Every per-batch
 *    input of the SAM stage is in the job: opt, n_processed, the batch's seqs,
 *    regs and pes. Region vectors of a block stay in that block's array.
 * 6. Order. The writer takes batches in batch order and, inside a batch, blocks
 *    in block order, so the output bytes are the stock concatenation.
 *
 * Error runs. The SAM stage of batch N starts only after the writer has put
 * batch N-1 into stdio (mem_out_batch_written). The PASS tasks find the first
 * pair with different names; only the SAM blocks up to the one holding it are
 * handed out, and the writer takes no block of such a batch. When err_fatal
 * fires there, stdout holds every older batch, complete, and nothing newer, and
 * the message names the first mismatched pair in batch order.
 */
#include "mempool.h"
#include <pthread.h>
#include <atomic>
#include <climits>
#include <deque>
#include <vector>
#include <time.h>
#include "FMI_search.h"
#include "thread_report.h"
#include "arena_retain.h"
#include "utils.h"
#ifdef BWAOPT_BAM_SORT
#include "bam_sort.h"
#endif

extern tprof_row tprof[LIM_R];

/* ---------------------------------------------------------------------------
 * Pool state.
 */
namespace {

constexpr int64_t seed_slots = int64_t(BATCH_SIZE) * AVG_SEEDS_PER_READ;
constexpr int max_compute = 2;
// Per read of a batch in compute: 2,072 bytes of chain and seed scratch,
// 72 bytes of entry copy and region vector, and its alignment regions.
constexpr size_t reserve_per_read = 4096;
constexpr size_t reserve_fixed = size_t{1} << 30;
constexpr int no_mismatch = INT_MAX;

inline uint64_t now_ns()
{
    timespec t{};
    clock_gettime(CLOCK_MONOTONIC, &t);
    return uint64_t(t.tv_sec) * 1000000000u + uint64_t(t.tv_nsec);
}

[[noreturn]] void out_of_memory(const char *what)
{
    fprintf(stderr, "ERROR: out of memory allocating %s\n", what);
    exit(EXIT_FAILURE);
}

// Chains and seeds of one block between its BWT and ALN tasks.
struct Scratch {
    mem_chain_v chains[BATCH_SIZE];
    mem_seed_t *seeds;
    Scratch *next;
};

enum Stage : uint8_t { PUBLISHED, BWT_RUNNING, BWT_DONE, ALN_RUNNING, ALN_DONE };
enum Kind : uint8_t { NONE, BWT, ALN, PASS, SAM, KINDS };

struct Block {
    bseq1_t *seqs;          // BWT and ALN input: the copy, or the batch's entries
    bseq1_t *copy;          // owned copy of streamed entries
    mem_alnreg_v *regs;     // [len]
    Scratch *scratch;
    int start, len;
    Stage stage;
    bool sam_done;
};

struct alignas(64) Thread {
    MemPool *pool;
    int tid;
    pthread_t th;
    uint64_t busy_ns[KINDS];
    uint64_t busy_ticks[KINDS];
    uint64_t cpu_ns[KINDS];    // thread CPU clock per task kind (BWAOPT_THREAD_CPU=1)
    uint64_t wait_ns;          // time blocked waiting for work
    int64_t tasks[KINDS];
};

struct Task {
    MemPoolJob *job = nullptr;
    Kind kind = NONE;
    int index = 0;
    Block *block = nullptr;
};

} // namespace

struct MemPoolJob {
    const mem_opt_t *opt;
    int64_t rb, n_processed;
    bool admitted = false, closed = false;
    bseq1_t *seqs = nullptr;
    int n = 0, nblk = 0;
    std::vector<Block *> blocks;
    int bwt_next = 0, bwt_done = 0, aln_ready = 0, aln_scan = 0, aln_done = 0;
    // insert sizes and pair names
    bool pe = false, has_pes0 = false;
    mem_pestat_t pes[4];
    size_t stride = 0;
    std::vector<mem_pestat_acc *> acc;   // per tid
    bool pass_open = false, pestat_done = false;
    int pass_chunk = 0, pass_tasks = 0, pass_next = 0, pass_done = 0;
    int first_bad = no_mismatch;         // first block holding a pair with different names
    // SAM
    bool releasing = false, sam_open = false;
    int sam_limit = 0, sam_next = 0, sam_done = 0;
    double c0 = 0, r0 = 0;
};

struct MemPool {
    worker_t *w;
    int nt;
    Thread *threads;
    pthread_mutex_t mu;
    pthread_cond_t cv_work;    // claimable work or stop
    pthread_cond_t cv_state;   // admission, block completion, stage completion
    std::deque<MemPoolJob *> jobs;   // unfinished jobs in batch order
    Scratch *free_scratch = nullptr;
    bool stream = true, stop = false;
    int compute_limit = max_compute;
    // statistics
    uint64_t created_ns = 0, first_publish_ns = 0, last_sam_ns = 0;
    uint64_t first_publish_ticks = 0, last_sam_ticks = 0;
    int64_t jobs_opened = 0, blocks_total = 0, streamed_blocks = 0;
    int64_t admitted_while_other = 0;
};

/* lock held. The first compute_limit unfinished jobs are admitted. */
static void admit(MemPool *p)
{
    const size_t limit = std::min(p->jobs.size(), size_t(p->compute_limit));
    for (size_t i = 0; i < limit; ++i) {
        MemPoolJob *j = p->jobs[i];
        if (!j->admitted) {
            j->admitted = true;
            if (i > 0) ++p->admitted_while_other;
        }
    }
    pthread_cond_broadcast(&p->cv_state);
}

static Block *new_block(bseq1_t *entries, bseq1_t *copy, int start, int len)
{
    auto *b = static_cast<Block *>(malloc(sizeof(Block)));
    auto *regs = static_cast<mem_alnreg_v *>(malloc(size_t(len > 0 ? len : 1) * sizeof(mem_alnreg_v)));
    if (!b || !regs) out_of_memory("pool block");
    *b = Block{copy ? copy : entries, copy, regs, nullptr, start, len, PUBLISHED, false};
    return b;
}

/* lock held. Appends published blocks and wakes threads. */
static void publish(MemPool *p, MemPoolJob *j, const std::vector<Block *> &fresh)
{
    if (fresh.empty()) return;
    if (!p->first_publish_ns) {
        p->first_publish_ns = now_ns();
        p->first_publish_ticks = __rdtsc();
    }
    j->blocks.insert(j->blocks.end(), fresh.begin(), fresh.end());
    p->blocks_total += int64_t(fresh.size());
    pthread_cond_broadcast(&p->cv_work);
}

static bool try_release(MemPool *p, MemPoolJob *j);

/* lock held: the job's insert sizes and pair names are known. */
static void pass_finished(MemPool *p, MemPoolJob *j)
{
    j->sam_limit = j->first_bad == no_mismatch ? j->nblk : j->first_bad + 1;
    j->pestat_done = true;
    pthread_cond_broadcast(&p->cv_state);
    try_release(p, j);
}

/* lock held: every ALN block of the job is done. */
static void start_pass(MemPool *p, MemPoolJob *j)
{
    pthread_cond_broadcast(&p->cv_state);
    if (!j->pe) {
        pass_finished(p, j);
        return;
    }
    j->stride = j->has_pes0 ? 0 : mem_pestat_stride(j->opt, j->n);
    j->acc.assign(p->nt, nullptr);
    j->pass_chunk = std::max(4, (j->nblk + 4 * p->nt - 1) / (4 * p->nt));
    j->pass_tasks = (j->nblk + j->pass_chunk - 1) / j->pass_chunk;
    j->pass_open = true;
    pthread_cond_broadcast(&p->cv_work);
}

/* lock held on entry and exit; drops it while merging. */
static void finish_pass(MemPool *p, MemPoolJob *j)
{
    pthread_mutex_unlock(&p->mu);
    if (!j->has_pes0) {
        fprintf(stderr, "[0000] Inferring insert size distribution of PE reads from data, "
                "l_pac: %ld, n: %d\n", (long)p->w->fmi->idx->bns->l_pac, j->n);
        mem_pestat_acc total;
        mem_pestat_acc_init(&total, j->stride);
        for (auto *&acc : j->acc)
            if (acc) {
                mem_pestat_merge(&total, acc);
                free(acc);
                acc = nullptr;
            }
        mem_pestat_finish(j->opt, &total, j->pes);
    }
    pthread_mutex_lock(&p->mu);
    pass_finished(p, j);
}

/* lock held. SAM(N) is released once pestat(N) is known and batch N-1 is
 * written. Releases happen in batch order, so the sorter's first-batch setup
 * runs before any SAM block. */
static bool try_release(MemPool *p, MemPoolJob *j)
{
    if (!j->pestat_done || j->sam_open || j->releasing || !mem_out_open(j->rb)) return false;
    j->releasing = true;
#ifdef BWAOPT_BAM_SORT
    if (BamSorter *sorter = j->opt->bam_sorter) {
        // The sorter sizes its automatic budget from the process's memory at
        // the first SAM stage. Two batches can be in compute, and the next
        // one's blocks (chain and seed scratch, entry copies, region arrays)
        // may not have reached their peak yet. Reserve one batch of them,
        // at reserve_per_read bytes per read of this batch, plus a fixed
        // margin, so the sorter never takes memory the aligner still needs.
        const size_t reserve = size_t(j->n) * reserve_per_read + reserve_fixed;
        pthread_mutex_unlock(&p->mu);
        if (j->rb == 0) sorter->set_aligner_reserve(reserve);
        sorter->begin_batch();
        pthread_mutex_lock(&p->mu);
    }
#endif
    j->releasing = false;
    j->sam_open = true;
    pthread_cond_broadcast(&p->cv_work);
    return true;
}

static void pool_on_written(void *arg)
{
    MemPool *p = static_cast<MemPool *>(arg);
    pthread_mutex_lock(&p->mu);
    // A release may drop the lock, and the job list may change meanwhile:
    // rescan from the front after each one.
    for (bool again = true; again;) {
        again = false;
        for (MemPoolJob *j : p->jobs)
            if (try_release(p, j)) { again = true; break; }
    }
    pthread_mutex_unlock(&p->mu);
}

/* lock held. Over admitted jobs in batch order: SAM, PASS, BWT, ALN. (complete()
 * may instead hand a finished BWT block's ALN task straight to its thread.) */
static Task claim(MemPool *p)
{
    Task t;
    for (MemPoolJob *j : p->jobs) {
        if (!j->admitted) break;
        t.job = j;
        if (j->sam_open && j->sam_next < j->sam_limit) {
            t.kind = SAM;
            t.index = j->sam_next++;
            t.block = j->blocks[t.index];
            return t;
        }
        if (j->pass_open && j->pass_next < j->pass_tasks) {
            t.kind = PASS;
            t.index = j->pass_next++;
            return t;
        }
        if (j->bwt_next < int(j->blocks.size())) {
            t.kind = BWT;
            t.index = j->bwt_next++;
            t.block = j->blocks[t.index];
            t.block->stage = BWT_RUNNING;
            t.block->scratch = p->free_scratch;
            if (p->free_scratch) p->free_scratch = p->free_scratch->next;
            return t;
        }
        if (j->aln_ready) {
            while (j->blocks[j->aln_scan]->stage >= ALN_RUNNING) ++j->aln_scan;
            int k = j->aln_scan;
            while (j->blocks[k]->stage != BWT_DONE) ++k;
            --j->aln_ready;
            t.kind = ALN;
            t.index = k;
            t.block = j->blocks[k];
            t.block->stage = ALN_RUNNING;
            return t;
        }
    }
    return Task{};
}

static int pass_range(MemPool *p, MemPoolJob *j, int task, int tid)
{
    const int begin = task * j->pass_chunk;
    const int end = std::min(j->nblk, begin + j->pass_chunk);
    mem_pestat_acc *acc = nullptr;
    if (!j->has_pes0) {
        acc = j->acc[tid];
        if (!acc) {
            acc = static_cast<mem_pestat_acc *>(malloc(sizeof(mem_pestat_acc)));
            if (!acc) out_of_memory("insert-size collector");
            mem_pestat_acc_init(acc, j->stride);
            j->acc[tid] = acc;
        }
    }
    const int64_t l_pac = p->w->fmi->idx->bns->l_pac;
    int bad = no_mismatch;
    for (int k = begin; k < end; ++k) {
        const Block *b = j->blocks[k];
        if (acc) mem_pestat_collect(j->opt, l_pac, b->len, b->regs, acc);
        if (bad == no_mismatch) {
            const bseq1_t *s = j->seqs + b->start;
            for (int i = 0; i + 1 < b->len; i += 2)
                if (strcmp(s[i].name, s[i + 1].name) != 0) { bad = k; break; }
        }
    }
    return bad;
}

static void run(MemPool *p, const Task &t, int tid)
{
    worker_t *w = p->w;
    MemPoolJob *j = t.job;
    Block *b = t.block;
    switch (t.kind) {
    case BWT:
        if (!b->scratch) {
            b->scratch = static_cast<Scratch *>(malloc(sizeof(Scratch)));
            if (!b->scratch) out_of_memory("pool chain scratch");
            b->scratch->seeds = static_cast<mem_seed_t *>(malloc(size_t(seed_slots) * sizeof(mem_seed_t)));
            if (!b->scratch->seeds) out_of_memory("pool seed buffer");
        }
        mem_bwt_block(j->opt, w->fmi, &w->mmc, j->n_processed, b->seqs, b->len,
                      b->scratch->chains, b->scratch->seeds, seed_slots, tid);
        break;
    case ALN:
        mem_aln_block(j->opt, w->fmi, w->ref_string, &w->mmc, j->n_processed, b->start,
                      b->seqs, b->regs, b->len, b->scratch->chains, tid);
        free(b->copy);
        b->copy = nullptr;
        b->seqs = nullptr;
        break;
    case SAM:
        mem_sam_block(j->opt, w->fmi, j->pes, j->n_processed, j->seqs + b->start, b->regs,
                      b->start, b->len, &w->mmc, tid);
        free(b->regs);
        b->regs = nullptr;
        break;
    default:
        break;
    }
}

/* lock held: bookkeeping after a task. Returns with the lock held. */
/* lock held: true when no admitted job has an ALN task ready to claim. */
static bool no_aln_ready(const MemPool *p)
{
    for (const MemPoolJob *j : p->jobs) {
        if (!j->admitted) break;
        if (j->aln_ready) return false;
    }
    return true;
}

static void complete(MemPool *p, const Task &t, int bad, Task *follow)
{
    MemPoolJob *j = t.job;
    Block *b = t.block;
    switch (t.kind) {
    case BWT:
        b->stage = BWT_DONE;
        ++j->bwt_done;
        if (j->closed && j->bwt_done == j->nblk) pthread_cond_broadcast(&p->cv_state);
        // When no other ALN task is ready, the worker that finished this BWT
        // task aligns the same block next, exactly as claim() would hand it
        // out (stage ALN_RUNNING, the ready count unchanged after its claim),
        // without waking idle workers for a task they could not get.
        if (follow && !p->stop && no_aln_ready(p)) {
            b->stage = ALN_RUNNING;
            follow->job = j;
            follow->kind = ALN;
            follow->index = t.index;
            follow->block = b;
            break;
        }
        ++j->aln_ready;
        pthread_cond_broadcast(&p->cv_work);
        break;
    case ALN:
        b->stage = ALN_DONE;
        b->scratch->next = p->free_scratch;
        p->free_scratch = b->scratch;
        b->scratch = nullptr;
        if (++j->aln_done == j->nblk && j->closed) start_pass(p, j);
        break;
    case PASS:
        j->first_bad = std::min(j->first_bad, bad);
        if (++j->pass_done == j->pass_tasks) finish_pass(p, j);
        break;
    case SAM: {
        b->sam_done = true;
        const uint64_t t_end = now_ns();
        if (t_end > p->last_sam_ns) {
            p->last_sam_ns = t_end;
            p->last_sam_ticks = __rdtsc();
        }
        ++j->sam_done;
        if (j->sam_done == j->sam_limit && j->sam_limit < j->nblk) {
            // The block with the mismatched pair did not exit: release the rest.
            j->sam_limit = j->nblk;
            pthread_cond_broadcast(&p->cv_work);
        }
        if (j->sam_done == j->nblk) {
            for (size_t i = 0; i < p->jobs.size(); ++i)
                if (p->jobs[i] == j) { p->jobs.erase(p->jobs.begin() + i); break; }
            fprintf(stderr, "\t[0000][ M::mem_process_seqs] Processed %d reads in %.3f "
                    "CPU sec, %.3f real sec\n", j->n, cputime() - j->c0, realtime() - j->r0);
            admit(p);
            pthread_cond_broadcast(&p->cv_work);
        }
        pthread_cond_broadcast(&p->cv_state);
        break;
    }
    default:
        break;
    }
}

static void *thread_main(void *arg)
{
    Thread *self = static_cast<Thread *>(arg);
    MemPool *p = self->pool;
    const int tid = self->tid;
    const bool cpu = thread_report::enabled();
    thread_report::name("w", tid);
    arena_retain::thread_arena();
    pthread_mutex_lock(&p->mu);
    Task follow;   // the block's ALN task handed on by complete(), if any
    for (;;) {
        Task t = follow.kind != NONE ? follow : claim(p);
        follow = Task{};
        if (t.kind == NONE) {
            if (p->stop) break;
            const uint64_t w0 = cpu ? now_ns() : 0;
            pthread_cond_wait(&p->cv_work, &p->mu);
            if (cpu) self->wait_ns += now_ns() - w0;
            continue;
        }
        pthread_mutex_unlock(&p->mu);
        const uint64_t t0 = now_ns(), c0 = __rdtsc();
        const uint64_t u0 = cpu ? thread_report::cpu_ns() : 0;
        int bad = no_mismatch;
        {
            static constexpr int phase[KINDS] = {0, thread_report::FP_TASK_BWT, thread_report::FP_TASK_ALN,
                                                 thread_report::FP_TASK_PASS, thread_report::FP_TASK_SAM};
            thread_report::FaultScope faults(phase[t.kind]);
            if (t.kind == PASS) bad = pass_range(p, t.job, t.index, tid);
            else run(p, t, tid);
        }
        if (cpu) self->cpu_ns[t.kind] += thread_report::cpu_ns() - u0;
        self->busy_ticks[t.kind] += __rdtsc() - c0;
        self->busy_ns[t.kind] += now_ns() - t0;
        ++self->tasks[t.kind];
        pthread_mutex_lock(&p->mu);
        complete(p, t, bad, &follow);
    }
    pthread_mutex_unlock(&p->mu);
    thread_report::finish("pool", tid);
    return nullptr;
}

/* ---------------------------------------------------------------------------
 * Interface.
 */
MemPool *mem_pool_create(worker_t &w)
{
    const char *setting = getenv("BWAOPT_POOL");
    if (setting && strcmp(setting, "0") == 0) return nullptr;
    if (w.nthreads < 1 || w.nthreads > MAX_THREADS) return nullptr;
    auto *p = new MemPool();
    p->created_ns = now_ns();
    p->w = &w;
    p->nt = w.nthreads;
    const char *stream = getenv("BWAOPT_POOL_STREAM");
    p->stream = !(stream && strcmp(stream, "0") == 0);
    const char *overlap = getenv("BWAOPT_POOL_OVERLAP");
    p->compute_limit = overlap && strcmp(overlap, "0") == 0 ? 1 : max_compute;
    pthread_mutex_init(&p->mu, nullptr);
    pthread_cond_init(&p->cv_work, nullptr);
    pthread_cond_init(&p->cv_state, nullptr);
    p->threads = new Thread[p->nt]();
    int started = 0;
    for (; started < p->nt; ++started) {
        Thread &t = p->threads[started];
        t.pool = p;
        t.tid = started;
        if (pthread_create(&t.th, nullptr, thread_main, &t) != 0) break;
    }
    if (started < p->nt) {
        fprintf(stderr, "[W::mem_pool] could not start %d threads; using per-stage threads\n", p->nt);
        pthread_mutex_lock(&p->mu);
        p->stop = true;
        pthread_cond_broadcast(&p->cv_work);
        pthread_mutex_unlock(&p->mu);
        for (int i = 0; i < started; ++i) pthread_join(p->threads[i].th, nullptr);
        pthread_mutex_destroy(&p->mu);
        pthread_cond_destroy(&p->cv_work);
        pthread_cond_destroy(&p->cv_state);
        delete[] p->threads;
        delete p;
        return nullptr;
    }
    mem_out_listen(pool_on_written, p);
    return p;
}

void mem_pool_destroy(MemPool *p)
{
    if (!p) return;
    pthread_mutex_lock(&p->mu);
    while (!p->jobs.empty()) pthread_cond_wait(&p->cv_state, &p->mu);
    const uint64_t drained_ns = now_ns();
    p->stop = true;
    pthread_cond_broadcast(&p->cv_work);
    pthread_mutex_unlock(&p->mu);
    mem_out_listen(nullptr, nullptr);
    uint64_t busy[KINDS] = {}, ticks[KINDS] = {}, cpu[KINDS] = {}, wait = 0;
    int64_t tasks[KINDS] = {};
    for (int i = 0; i < p->nt; ++i) {
        pthread_join(p->threads[i].th, nullptr);
        const Thread &t = p->threads[i];
        for (int k = 0; k < KINDS; ++k) {
            busy[k] += t.busy_ns[k];
            ticks[k] += t.busy_ticks[k];
            cpu[k] += t.cpu_ns[k];
            tasks[k] += t.tasks[k];
        }
        wait += t.wait_ns;
        if (thread_report::enabled())
            fprintf(stderr, "[POOL-CPU] tid %d busy BWT %.3f ALN %.3f PASS %.3f SAM %.3f cpu BWT %.3f ALN %.3f "
                    "PASS %.3f SAM %.3f wait %.3f\n", i, t.busy_ns[BWT] * 1e-9, t.busy_ns[ALN] * 1e-9,
                    t.busy_ns[PASS] * 1e-9, t.busy_ns[SAM] * 1e-9, t.cpu_ns[BWT] * 1e-9, t.cpu_ns[ALN] * 1e-9,
                    t.cpu_ns[PASS] * 1e-9, t.cpu_ns[SAM] * 1e-9, t.wait_ns * 1e-9);
    }
    thread_report::print_fault_phases();
    if (thread_report::enabled())
        fprintf(stderr, "[POOL-TIME] create to first block %.3f s, first block to last SAM block %.3f s, "
                "last SAM block to last job released %.3f s, to threads joined %.3f s\n",
                (p->first_publish_ns - p->created_ns) * 1e-9, (p->last_sam_ns - p->first_publish_ns) * 1e-9,
                (drained_ns - p->last_sam_ns) * 1e-9, (now_ns() - drained_ns) * 1e-9);
    if (thread_report::enabled())
        fprintf(stderr, "[POOL-CPU] total busy BWT %.2f ALN %.2f PASS %.3f SAM %.2f cpu BWT %.2f ALN %.2f "
                "PASS %.3f SAM %.2f wait %.2f thread-s\n", busy[BWT] * 1e-9, busy[ALN] * 1e-9,
                busy[PASS] * 1e-9, busy[SAM] * 1e-9, cpu[BWT] * 1e-9, cpu[ALN] * 1e-9, cpu[PASS] * 1e-9,
                cpu[SAM] * 1e-9, wait * 1e-9);
    while (Scratch *s = p->free_scratch) {
        p->free_scratch = s->next;
        free(s->seeds);
        free(s);
    }
    const double window = p->last_sam_ns > p->first_publish_ns ? (p->last_sam_ns - p->first_publish_ns) * 1e-9 : 0;
    const double total = (busy[BWT] + busy[ALN] + busy[PASS] + busy[SAM]) * 1e-9;
    const double idle = window * p->nt - total;
    fprintf(stderr, "[POOL] threads %d, batches %ld (%ld admitted beside another), blocks %ld (%ld streamed); "
            "tasks BWT %ld ALN %ld PASS %ld SAM %ld\n", p->nt, (long)p->jobs_opened, (long)p->admitted_while_other,
            (long)p->blocks_total, (long)p->streamed_blocks, (long)tasks[BWT], (long)tasks[ALN],
            (long)tasks[PASS], (long)tasks[SAM]);
    fprintf(stderr, "[POOL] window %.3f s from the first published block to the last SAM block; thread-s "
            "BWT %.2f ALN %.2f PASS %.3f SAM %.2f; idle %.2f thread-s (%.2f%% of threads x window)\n",
            window, busy[BWT] * 1e-9, busy[ALN] * 1e-9, busy[PASS] * 1e-9, busy[SAM] * 1e-9,
            idle, window > 0 ? 100.0 * idle / (window * p->nt) : 0.0);
    // Profile rows: stages overlap, so these are per-thread averages of busy time.
    tprof[WORKER10][0] += (ticks[BWT] + ticks[ALN]) / p->nt;
    tprof[WORKER20][0] += ticks[SAM] / p->nt;
    tprof[MEM_PROCESS2][0] += p->last_sam_ticks - p->first_publish_ticks;
    pthread_mutex_destroy(&p->mu);
    pthread_cond_destroy(&p->cv_work);
    pthread_cond_destroy(&p->cv_state);
    delete[] p->threads;
    delete p;
}

MemPoolJob *mem_pool_open(MemPool *p, const mem_opt_t *opt, int64_t rb, int64_t n_processed)
{
    auto *j = new MemPoolJob();
    j->opt = opt;
    j->rb = rb;
    j->n_processed = n_processed;
    j->pe = (opt->flag & MEM_F_PE) != 0;
    j->c0 = cputime();
    j->r0 = realtime();
    pthread_mutex_lock(&p->mu);
    ++p->jobs_opened;
    p->jobs.push_back(j);
    admit(p);
    pthread_mutex_unlock(&p->mu);
    return j;
}

void mem_pool_stream(MemPool *p, MemPoolJob *j, const bseq1_t *seqs, int n)
{
    if (!p->stream) return;
    pthread_mutex_lock(&p->mu);
    const bool admitted = j->admitted;
    const int have = int(j->blocks.size());
    pthread_mutex_unlock(&p->mu);
    const int full = n / BATCH_SIZE;
    if (!admitted || full <= have) return;
    // Only this thread appends to the job before it is closed.
    std::vector<Block *> fresh;
    fresh.reserve(full - have);
    for (int k = have; k < full; ++k) {
        auto *copy = static_cast<bseq1_t *>(malloc(BATCH_SIZE * sizeof(bseq1_t)));
        if (!copy) out_of_memory("streamed block");
        memcpy(copy, seqs + int64_t(k) * BATCH_SIZE, BATCH_SIZE * sizeof(bseq1_t));
        fresh.push_back(new_block(nullptr, copy, k * BATCH_SIZE, BATCH_SIZE));
    }
    pthread_mutex_lock(&p->mu);
    p->streamed_blocks += int64_t(fresh.size());
    publish(p, j, fresh);
    pthread_mutex_unlock(&p->mu);
}

void mem_pool_close(MemPool *p, MemPoolJob *j, bseq1_t *seqs, int n, int64_t n_processed,
                    const mem_pestat_t *pes0)
{
    assert(n_processed == j->n_processed);
    (void)n_processed;
    pthread_mutex_lock(&p->mu);
    while (!j->admitted) pthread_cond_wait(&p->cv_state, &p->mu);
    const int have = int(j->blocks.size());
    pthread_mutex_unlock(&p->mu);
    const int nblk = (n + BATCH_SIZE - 1) / BATCH_SIZE;
    assert(have <= nblk);
    std::vector<Block *> fresh;
    fresh.reserve(nblk - have);
    for (int k = have; k < nblk; ++k) {
        const int start = k * BATCH_SIZE;
        fresh.push_back(new_block(seqs + start, nullptr, start, std::min(BATCH_SIZE, n - start)));
    }
    if (pes0) memcpy(j->pes, pes0, 4 * sizeof(mem_pestat_t));
    pthread_mutex_lock(&p->mu);
    j->seqs = seqs;
    j->n = n;
    j->nblk = nblk;
    j->has_pes0 = pes0 != nullptr;
    j->closed = true;
    publish(p, j, fresh);
    if (j->bwt_done == j->nblk) pthread_cond_broadcast(&p->cv_state);
    if (j->aln_done == j->nblk) start_pass(p, j);
    pthread_mutex_unlock(&p->mu);
}

int mem_pool_blocks(const MemPoolJob *j)
{
    return j->nblk;
}

void mem_pool_wait_block(MemPool *p, MemPoolJob *j, int k)
{
    pthread_mutex_lock(&p->mu);
    for (;;) {
        if (j->pestat_done && j->first_bad != no_mismatch) {
            if (j->sam_done == j->nblk) break;
        } else if (j->blocks[k]->sam_done) {
            break;
        }
        pthread_cond_wait(&p->cv_state, &p->mu);
    }
    pthread_mutex_unlock(&p->mu);
}

void mem_pool_wait_all(MemPool *p, MemPoolJob *j)
{
    pthread_mutex_lock(&p->mu);
    while (j->sam_done < j->nblk) pthread_cond_wait(&p->cv_state, &p->mu);
    pthread_mutex_unlock(&p->mu);
}

void mem_pool_release(MemPool *p, MemPoolJob *j)
{
    (void)p;
    for (Block *b : j->blocks) {
        free(b->copy);
        free(b->regs);
        free(b);
    }
    delete j;
}

static bool every_job(MemPool *p, int MemPoolJob::*done)
{
    for (MemPoolJob *j : p->jobs)
        if (!j->closed || j->*done < j->nblk) return false;
    return true;
}

void mem_pool_wait_bwt(MemPool *p)
{
    pthread_mutex_lock(&p->mu);
    while (!every_job(p, &MemPoolJob::bwt_done)) pthread_cond_wait(&p->cv_state, &p->mu);
    pthread_mutex_unlock(&p->mu);
}

void mem_pool_wait_aln(MemPool *p)
{
    pthread_mutex_lock(&p->mu);
    while (!every_job(p, &MemPoolJob::aln_done)) pthread_cond_wait(&p->cv_state, &p->mu);
    pthread_mutex_unlock(&p->mu);
}
