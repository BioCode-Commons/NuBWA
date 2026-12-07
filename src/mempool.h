/* Persistent worker pool for the pipelined I/O path (see mempool.cpp).
 *
 * A job is one batch as the batcher builds it, equivalent to one stock
 * mem_process_seqs call. Its reads are split into the stock BATCH_SIZE blocks.
 * Each block runs BWT, then ALN; after every ALN block of the job, a parallel
 * pass collects insert sizes and checks pair names; then the SAM blocks run.
 * Up to two jobs are in compute, so the SAM blocks of one batch run beside the
 * BWT and ALN blocks of the next. Output is taken block by block, in batch
 * order and then block order.
 */
#ifndef NUBWA_MEMPOOL_H
#define NUBWA_MEMPOOL_H

#include "bwamem.h"

struct MemPool;
struct MemPoolJob;

// Threads = w.nthreads, with tid = thread index for the whole run. NULL if the
// pool is disabled (BWAOPT_POOL=0) or a thread could not be started.
MemPool *mem_pool_create(worker_t &w);
// Waits until every job has been released, joins the threads, prints statistics.
void mem_pool_destroy(MemPool *pool);

/* Batcher thread, in batch order. A job is opened before its first block is
 * published. mem_pool_stream publishes every complete block of seqs[0, n) that
 * is not yet published, if the job is admitted (at most two jobs in compute);
 * the entries are copied, the strings they point to must stay valid. */
MemPoolJob *mem_pool_open(MemPool *pool, const mem_opt_t *opt, int64_t rb, int64_t n_processed);
void mem_pool_stream(MemPool *pool, MemPoolJob *job, const bseq1_t *seqs, int n);

/* Compute driver, in batch order: the batch is complete. Blocks until the job
 * is admitted, then publishes the remaining blocks from the final array. */
void mem_pool_close(MemPool *pool, MemPoolJob *job, bseq1_t *seqs, int n, int64_t n_processed,
                    const mem_pestat_t *pes0);

/* Writer thread. mem_pool_blocks is valid after close. mem_pool_wait_block
 * returns once the SAM stage of block k has finished. If the batch holds a pair
 * with different names, it waits for every SAM block instead: the block with
 * that pair exits the process, and no block of the batch is written.
 * mem_pool_release frees the job after its last block has been taken. */
int mem_pool_blocks(const MemPoolJob *job);
void mem_pool_wait_block(MemPool *pool, MemPoolJob *job, int k);
void mem_pool_wait_all(MemPool *pool, MemPoolJob *job);
void mem_pool_release(MemPool *pool, MemPoolJob *job);

/* Final batch: wait until every BWT (ALN) block of every job has finished, so
 * that the checkpoints (the expanded reference) can be released. Only after
 * the last job is closed. */
void mem_pool_wait_bwt(MemPool *pool);
void mem_pool_wait_aln(MemPool *pool);

#endif
