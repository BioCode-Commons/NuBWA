/*************************************************************************************
                           The MIT License

   BWA-MEM2  (Sequence alignment using Burrows-Wheeler Transform),
   Copyright (C) 2019  Intel Corporation, Heng Li.

   Permission is hereby granted, free of charge, to any person obtaining
   a copy of this software and associated documentation files (the
   "Software"), to deal in the Software without restriction, including
   without limitation the rights to use, copy, modify, merge, publish,
   distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to
   the following conditions:

   The above copyright notice and this permission notice shall be
   included in all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
   SOFTWARE.

Authors: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>;
         Heng Li <hli@jimmy.harvard.edu>
*****************************************************************************************/

#include <chrono>
#include <iostream>
#include <new>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if NUMA_ENABLED
#include <numa.h>
#endif
#include <sstream>
#include "fastmap.h"
#include "exact_table.h"
#include "exact_table_builder.h"
#include "FMI_search.h"
#include "cross_witness.h"
#include "cross_witness_binding.h"
#include "index_memory.h"
#include "teardown_overlap.h"
#include "expanded_reference.h"
#include "pac_binding.h"
#include "fm_core.h"
#include "expanded_reference_map.h"
#include <sys/stat.h>
#include "first_bwt.h"
#include <cerrno>
#include <getopt.h>
#ifdef BWAOPT_BAM
#include "bam_encode.h"
#include "bgzf_writer.h"
#include "run.h"
#include "run_trace.h"
#endif
#include "mech_scratch.h"
#ifdef NUBWA_SRA
#include "sra_reader.h"
#include <algorithm>
#include <stdexcept>
#include <sys/stat.h>
#endif

#if AFF && (__linux__)
#include <sys/sysinfo.h>
int affy[256];
#endif

// --------------
extern tprof_row tprof[LIM_R];
// ---------------

void __cpuid(unsigned int i, unsigned int cpuid[4]) {
#ifdef _WIN32
    __cpuid((int *) cpuid, (int)i);

#else
    asm volatile
        ("cpuid" : "=a" (cpuid[0]), "=b" (cpuid[1]), "=c" (cpuid[2]), "=d" (cpuid[3])
            : "0" (i), "2" (0));
#endif
}


int HTStatus()
{
    unsigned int cpuid[4];
    char platform_vendor[12];
    __cpuid(0, cpuid);
    ((unsigned int *)platform_vendor)[0] = cpuid[1]; // B
    ((unsigned int *)platform_vendor)[1] = cpuid[3]; // D
    ((unsigned int *)platform_vendor)[2] = cpuid[2]; // C
    std::string platform = std::string(platform_vendor, 12);

    __cpuid(1, cpuid);
    unsigned int platform_features = cpuid[3]; //D

    // __cpuid(1, cpuid);
    unsigned int num_logical_cpus = (cpuid[1] >> 16) & 0xFF; // B[23:16]
    // fprintf(stderr, "#logical cpus: ", num_logical_cpus);

    unsigned int num_cores = -1;
    if (platform == "GenuineIntel") {
        __cpuid(4, cpuid);
        num_cores = ((cpuid[0] >> 26) & 0x3f) + 1; //A[31:26] + 1
        fprintf(stderr, "Platform vendor: Intel.\n");
    } else  {
        fprintf(stderr, "Platform vendor unknown.\n");
    }

    // fprintf(stderr, "#physical cpus: ", num_cores);

    int ht = platform_features & (1 << 28) && num_cores < num_logical_cpus;
    if (ht)
        fprintf(stderr, "CPUs support hyperThreading !!\n");

    return ht;
}


/*** Memory pre-allocations ***/
void memoryAlloc(ktp_aux_t *aux, worker_t &w, int32_t nreads, int32_t nthreads)
{
    mem_opt_t *opt = aux->opt;
    int32_t memSize = nreads;
    int32_t readLen = READ_LEN;

    /* Mem allocation section for core kernels */
    w.regs = NULL; w.chain_ar = NULL; w.seedBuf = NULL;

    w.regs = (mem_alnreg_v *) calloc(memSize, sizeof(mem_alnreg_v));
    w.chain_ar = (mem_chain_v*) malloc (memSize * sizeof(mem_chain_v));
    w.seedBuf = (mem_seed_t *) calloc(sizeof(mem_seed_t),  memSize * AVG_SEEDS_PER_READ);

    if (!w.regs || !w.chain_ar || !w.seedBuf)
        err_fatal_simple("out of memory allocating initial chaining buffers");

    w.seedBufSize = BATCH_SIZE * AVG_SEEDS_PER_READ;

    /*** printing ***/
    int64_t allocMem = memSize * sizeof(mem_alnreg_v) +
        memSize * sizeof(mem_chain_v) +
        sizeof(mem_seed_t) * memSize * AVG_SEEDS_PER_READ;
    fprintf(stderr, "------------------------------------------\n");
    fprintf(stderr, "1. Memory pre-allocation for Chaining: %0.4lf MB\n", allocMem/1e6);


    /* SWA mem allocation */
    int64_t wsize = BATCH_SIZE * SEEDS_PER_READ;
    // Sequence storage grows to fit each block; pair metadata keeps its own capacity.
    const int64_t seq_capacity = BATCH_SIZE * AVG_SEEDS_PER_READ;
    for(int l=0; l<nthreads; l++)
    {
        w.mmc.seqBufLeftRef[l*CACHE_LINE]  = (uint8_t *)
            _mm_malloc(seq_capacity * MAX_SEQ_LEN_REF * sizeof(int8_t) + MAX_LINE_LEN, 64);
        w.mmc.seqBufLeftQer[l*CACHE_LINE]  = (uint8_t *)
            _mm_malloc(seq_capacity * MAX_SEQ_LEN_QER * sizeof(int8_t) + MAX_LINE_LEN, 64);
        w.mmc.seqBufRightRef[l*CACHE_LINE] = (uint8_t *)
            _mm_malloc(seq_capacity * MAX_SEQ_LEN_REF * sizeof(int8_t) + MAX_LINE_LEN, 64);
        w.mmc.seqBufRightQer[l*CACHE_LINE] = (uint8_t *)
            _mm_malloc(seq_capacity * MAX_SEQ_LEN_QER * sizeof(int8_t) + MAX_LINE_LEN, 64);

        w.mmc.wsize_buf_ref[l*CACHE_LINE] = seq_capacity * MAX_SEQ_LEN_REF;
        w.mmc.wsize_buf_qer[l*CACHE_LINE] = seq_capacity * MAX_SEQ_LEN_QER;

        if (!w.mmc.seqBufLeftRef[l*CACHE_LINE] || !w.mmc.seqBufLeftQer[l*CACHE_LINE] ||
            !w.mmc.seqBufRightRef[l*CACHE_LINE] || !w.mmc.seqBufRightQer[l*CACHE_LINE])
            err_fatal_simple("out of memory allocating initial BSW sequence buffers");
    }

    for(int l=0; l<nthreads; l++) {
        w.mmc.seqPairArrayAux[l]      = (SeqPair *) malloc((wsize + MAX_LINE_LEN)* sizeof(SeqPair));
        w.mmc.seqPairArrayLeft128[l]  = (SeqPair *) malloc((wsize + MAX_LINE_LEN)* sizeof(SeqPair));
        w.mmc.seqPairArrayRight128[l] = (SeqPair *) malloc((wsize + MAX_LINE_LEN)* sizeof(SeqPair));
        w.mmc.wsize[l] = wsize;
        w.mmc.scratch[l] = new (std::nothrow) mech_scratch;
        w.mmc.bsw[l] = NULL;

        if (!w.mmc.seqPairArrayAux[l] || !w.mmc.seqPairArrayLeft128[l] ||
            !w.mmc.seqPairArrayRight128[l] || !w.mmc.scratch[l])
            err_fatal_simple("out of memory allocating initial BSW worker buffers");
    }


    allocMem = (seq_capacity * MAX_SEQ_LEN_REF * sizeof(int8_t) + MAX_LINE_LEN) * opt->n_threads * 2+
        (seq_capacity * MAX_SEQ_LEN_QER * sizeof(int8_t) + MAX_LINE_LEN) * opt->n_threads  * 2 +
        wsize * sizeof(SeqPair) * opt->n_threads * 3;
    fprintf(stderr, "2. Memory pre-allocation for BSW: %0.4lf MB\n", allocMem/1e6);

    int64_t smem_cap0 = (int64_t) BATCH_MUL * BATCH_SIZE * readLen;
    for (int l=0; l<nthreads; l++)
    {
        // BATCH_MUL accounts for smems per reads in smem kernel
        // wsize_mem: matchArray entries; wsize_mem_s: enc_qdb bytes;
        // wsize_mem_r: min_intv_ar / query_pos_ar / rid entries
        w.mmc.wsize_mem[l]     = smem_cap0;
        w.mmc.wsize_mem_s[l]     = smem_cap0;
        w.mmc.wsize_mem_r[l]     = smem_cap0;
        w.mmc.matchArray[l]    = (SMEM *) _mm_malloc(w.mmc.wsize_mem[l] * sizeof(SMEM), 64);
        w.mmc.min_intv_ar[l]   = (int32_t *) malloc(w.mmc.wsize_mem[l] * sizeof(int32_t));
        w.mmc.query_pos_ar[l]  = (int32_t *) malloc(w.mmc.wsize_mem[l] * sizeof(int32_t));
        w.mmc.enc_qdb[l]       = (uint8_t *) malloc(w.mmc.wsize_mem[l] * sizeof(uint8_t));
        w.mmc.rid[l]           = (int32_t *) malloc(w.mmc.wsize_mem[l] * sizeof(int32_t));
        w.mmc.lim[l]           = (int32_t *) _mm_malloc((BATCH_SIZE + 32) * sizeof(int32_t), 64); // candidate not for reallocation, deferred for next round of changes.
        if (!w.mmc.matchArray[l] || !w.mmc.min_intv_ar[l] || !w.mmc.query_pos_ar[l] ||
            !w.mmc.enc_qdb[l] || !w.mmc.rid[l] || !w.mmc.lim[l])
            err_fatal_simple("out of memory allocating initial SMEM worker buffers");
    }

    allocMem = nthreads * BATCH_MUL * BATCH_SIZE * readLen * sizeof(SMEM) +
        nthreads * BATCH_MUL * BATCH_SIZE * readLen *sizeof(int32_t) +
        nthreads * BATCH_MUL * BATCH_SIZE * readLen *sizeof(int32_t) +
        nthreads * BATCH_MUL * BATCH_SIZE * readLen *sizeof(int32_t) +
        nthreads * (BATCH_SIZE + 32) * sizeof(int32_t);
    fprintf(stderr, "3. Memory pre-allocation for BWT: %0.4lf MB\n", allocMem/1e6);
    fprintf(stderr, "------------------------------------------\n");
}

ktp_data_t *kt_pipeline(void *shared, int step, void *data, mem_opt_t *opt,
                        worker_t &w, teardown::ExpandedReference *final_reference_owner
                        , first_bwt::Progress *prefix
                        )
{
    ktp_aux_t *aux = (ktp_aux_t*) shared;
    ktp_data_t *ret = (ktp_data_t*) data;

    if (step == 0)
    {
        ktp_data_t *ret = (ktp_data_t *) calloc(1, sizeof(ktp_data_t));
        assert(ret != NULL);
        uint64_t tim = __rdtsc();
#ifdef BWAOPT_BAM
        RunStage decode(aux->run_trace, "decode", true, -1);
#endif

        /* Read "reads" from input file (fread) */
        int64_t sz = 0;
        ret->seqs = bseq_read_orig(aux->task_size,
                                   &ret->n_seqs,
                                   aux->ks, aux->ks2,
                                   &sz
#ifdef BWAOPT_BAM
                                   , aux->bam ? &aux->bam_input_failed : nullptr
#endif
                                   );

        tprof[READ_IO][0] += __rdtsc() - tim;

        fprintf(stderr, "[0000] read_chunk: %ld, work_chunk_size: %ld, nseq: %d\n",
                aux->task_size, sz, ret->n_seqs);

        if (ret->seqs == 0) {
            free(ret);
            return 0;
        }
        if (!aux->copy_comment){
            for (int i = 0; i < ret->n_seqs; ++i){
                free(ret->seqs[i].comment);
                ret->seqs[i].comment = 0;
            }
        }
        {
            int64_t size = 0;
            for (int i = 0; i < ret->n_seqs; ++i) size += ret->seqs[i].l_seq;

            fprintf(stderr, "\t[0000][ M::%s] read %d sequences (%ld bp)...\n",
                    __func__, ret->n_seqs, (long)size);
        }

        return ret;
    } // Step 0
    else if (step == 1)  /* Step 2: Main processing-engine */
    {
        static int task = 0;
#ifdef BWAOPT_BAM
        if (aux->run_trace)
            w.nthreads = aux->run_trace->workers(opt->n_threads);
        RunStage align(aux->run_trace, "align", false, task, w.nthreads);
#endif
        if (w.nreads < ret->n_seqs)
        {
            fprintf(stderr, "[0000] Reallocating initial memory allocations!!\n");
            mem_alnreg_v *saved = nullptr;
            if (prefix && prefix->reads) {
                // ALN owns and frees the prefix chains and spilled seeds.
                first_bwt::align_before_growth(w, ret->seqs, *prefix);
                saved = w.regs;
            } else
            free(w.regs);
            free(w.chain_ar); free(w.seedBuf);
            w.nreads = ret->n_seqs;
            w.regs = (mem_alnreg_v *) calloc(w.nreads, sizeof(mem_alnreg_v));
            if (saved) {
                assert(w.regs != nullptr);
                memcpy(w.regs, saved, size_t(prefix->reads) * sizeof(mem_alnreg_v));
                free(saved);
            }
            w.chain_ar = (mem_chain_v*) malloc (w.nreads * sizeof(mem_chain_v));
            const size_t seed_count = size_t(w.nreads) * AVG_SEEDS_PER_READ;
            w.seedBuf = (mem_seed_t *) calloc(sizeof(mem_seed_t), seed_count);
            assert(w.regs != NULL); assert(w.chain_ar != NULL); assert(w.seedBuf != NULL);
        }

        fprintf(stderr, "[0000] Calling mem_process_seqs.., task: %d\n", task++);
        // Output order of this batch; its SAM stage waits until the older batches are written.
        static int64_t next_batch = 0;
        w.rb = next_batch++;

        uint64_t tim = __rdtsc();
        if (opt->flag & MEM_F_SMARTPE)
        {
            bseq1_t *sep[2];
            int n_sep[2];
            mem_opt_t tmp_opt = *opt;

            bseq_classify(ret->n_seqs, ret->seqs, n_sep, sep);

            fprintf(stderr, "[M::%s] %d single-end sequences; %d paired-end sequences.....\n",
                    __func__, n_sep[0], n_sep[1]);

            if (n_sep[0]) {
                tmp_opt.flag &= ~MEM_F_PE;
                /* single-end sequences, in the mixture */
                mem_process_seqs(&tmp_opt,
                                 aux->n_processed,
                                 n_sep[0],
                                 sep[0],
                                 0,
                                 w);

                for (int i = 0; i < n_sep[0]; ++i)
                    ret->seqs[sep[0][i].id].sam = sep[0][i].sam;
            }
            if (n_sep[1]) {
                tmp_opt.flag |= MEM_F_PE;
                /* paired-end sequences, in the mixture */
                mem_process_seqs(&tmp_opt,
                                 aux->n_processed + n_sep[0],
                                 n_sep[1],
                                 sep[1],
                                 aux->pes0,
                                 w);

                for (int i = 0; i < n_sep[1]; ++i)
                    ret->seqs[sep[1][i].id].sam = sep[1][i].sam;
            }
            free(sep[0]); free(sep[1]);
        }
        else {
            /* pure (single/paired-end), reads processing */
            mem_process_seqs(opt,
                             aux->n_processed,
                             ret->n_seqs,
                             ret->seqs,
                             aux->pes0,
                             w, final_reference_owner
                             , prefix
                             );
        }
        tprof[MEM_PROCESS2][0] += __rdtsc() - tim;
        if (prefix) tprof[MEM_PROCESS2][0] += prefix->early_ticks;
                
        aux->n_processed += ret->n_seqs;
        return ret;
    }
    /* Step 3: Write output */
    else if (step == 2)
    {
#ifdef BWAOPT_BAM
        RunStage encode(aux->run_trace, "encode", true, -1);
#endif
        uint64_t tim = __rdtsc();

        for (int i = 0; i < ret->n_seqs; ++i)
        {
            if (ret->seqs[i].sam && !aux->output_failed) {
#ifdef BWAOPT_BAM
                if (aux->bam) bam_write_read(*aux->bam, ret->seqs[i].sam);
                else
#endif
                    aux->output_failed = fputs(ret->seqs[i].sam, aux->fp) == EOF;
            }
            free(ret->seqs[i].name); free(ret->seqs[i].comment);
            free(ret->seqs[i].seq); free(ret->seqs[i].qual);
            free(ret->seqs[i].sam);
        }
        mem_out_batch_written();   // in stdio: the next batch's SAM stage may start
        free(ret->seqs);
        free(ret);
        tprof[SAM_IO][0] += __rdtsc() - tim;

        return 0;
    } // step 2

    return 0;
}


ktp_data_t *kt_pipeline(void *shared, int step, void *data, mem_opt_t *opt, worker_t &w,
                         teardown::ExpandedReference *final_reference_owner)
{
    return kt_pipeline(shared, step, data, opt, w, final_reference_owner, nullptr);
}

static void *ktp_worker(void *data)
{
    ktp_worker_t *w = (ktp_worker_t*) data;
    ktp_t *p = w->pl;

    while (w->step < p->n_steps) {
        // test whether we can kick off the job with this worker
        int pthread_ret = pthread_mutex_lock(&p->mutex);
        assert(pthread_ret == 0);
        for (;;) {
            int i;
            // test whether another worker is doing the same step
            for (i = 0; i < p->n_workers; ++i) {
                if (w == &p->workers[i]) continue; // ignore itself
                if (p->workers[i].step <= w->step && p->workers[i].index < w->index)
                    break;
            }
            if (i == p->n_workers) break; // no workers with smaller indices are doing w->step or the previous steps
            pthread_ret = pthread_cond_wait(&p->cv, &p->mutex);
            assert(pthread_ret == 0);
        }
        pthread_ret = pthread_mutex_unlock(&p->mutex);
        assert(pthread_ret == 0);

        // working on w->step
        w->data = kt_pipeline(p->shared, w->step, w->step? w->data : 0, w->opt, *(w->w)); // for the first step, input is NULL

        // update step and let other workers know
        pthread_ret = pthread_mutex_lock(&p->mutex);
        assert(pthread_ret == 0);
        w->step = w->step == p->n_steps - 1 || w->data? (w->step + 1) % p->n_steps : p->n_steps;

        if (w->step == 0) w->index = p->index++;
        pthread_ret = pthread_cond_broadcast(&p->cv);
        assert(pthread_ret == 0);
        pthread_ret = pthread_mutex_unlock(&p->mutex);
        assert(pthread_ret == 0);
    }
    pthread_exit(0);
}

extern int pipeio_run(ktp_aux_t *aux, mem_opt_t *opt, worker_t &w, teardown::ExpandedReference &reference,
                      const int *in_fds
                      , bool named_inputs
                      );
extern int pipeio_enabled(int no_mt_io, int nfds, int *fds);

static int process(void *shared, gzFile gfp, gzFile gfp2, int pipe_threads, int use_pipeio, teardown::ExpandedReference &reference,
                   const int *in_fds
                   , bool named_inputs
                   )
{
    ktp_aux_t   *aux = (ktp_aux_t*) shared;
    worker_t     w;
    mem_opt_t   *opt = aux->opt;
    int32_t nthreads = opt->n_threads; // global variable for profiling!
    w.nthreads = opt->n_threads;
    w.rb = 0;

#if NUMA_ENABLED
    int  deno = 1;
    int tc = numa_num_task_cpus();
    int tn = numa_num_task_nodes();
    int tcc = numa_num_configured_cpus();
    fprintf(stderr, "num_cpus: %d, num_numas: %d, configured cpus: %d\n", tc, tn, tcc);
    int ht = HTStatus();
    if (ht) deno = 2;

    if (nthreads < tcc/tn/deno) {
        fprintf(stderr, "Enabling single numa domain...\n\n");
        // numa_set_preferred(0);
        // bitmask mask(0);
        struct bitmask *mask = numa_bitmask_alloc(numa_num_possible_nodes());
        numa_bitmask_clearall(mask);
        numa_bitmask_setbit(mask, 0);
        numa_bind(mask);
        numa_bitmask_free(mask);
    }
#endif
#if AFF && (__linux__)
    { // Affinity/HT stuff
        unsigned int cpuid[4];
        asm volatile
            ("cpuid" : "=a" (cpuid[0]), "=b" (cpuid[1]), "=c" (cpuid[2]), "=d" (cpuid[3])
             : "0" (0xB), "2" (1));
        int num_logical_cpus = cpuid[1] & 0xFFFF;

        asm volatile
            ("cpuid" : "=a" (cpuid[0]), "=b" (cpuid[1]), "=c" (cpuid[2]), "=d" (cpuid[3])
             : "0" (0xB), "2" (0));
        int num_ht = cpuid[1] & 0xFFFF;
        int num_total_logical_cpus = get_nprocs_conf();
        int num_sockets = num_total_logical_cpus / num_logical_cpus;
        fprintf(stderr, "#sockets: %d, #cores/socket: %d, #logical_cpus: %d, #ht/core: %d\n",
                num_sockets, num_logical_cpus/num_ht, num_total_logical_cpus, num_ht);

        for (int i=0; i<num_total_logical_cpus; i++) affy[i] = i;
        int slookup[256] = {-1};

        if (num_ht == 2 && num_sockets == 2)  // generalize it for n sockets
        {
            for (int i=0; i<num_total_logical_cpus; i++) {
                std::ostringstream ss;
                ss << i;
                std::string str = "/sys/devices/system/cpu/cpu"+ ss.str();
                str = str +"/topology/thread_siblings_list";
                // std::cout << str << std::endl;
                // std::string str = "cpu.txt";
                FILE *fp = fopen(str.c_str(), "r");
                if (fp == NULL) {
                    fprintf("Error: Cant open the file..\n");
                    break;
                }
                else {
                    int a, b, v;
                    char ch[10] = {'\0'};
                    fgets(ch, 10, fp);
                    v = sscanf(ch, "%u,%u",&a,&b);
                    if (v == 1) v = sscanf(ch, "%u-%u",&a,&b);
                    if (v == 1) {
                        fprintf(stderr, "Mis-match between HT and threads_sibling_list...%s\n", ch);
                        fprintf(stderr, "Continuing with default affinity settings..\n");
                        break;
                    }
                    slookup[a] = 1;
                    slookup[b] = 2;
                    fclose(fp);
                }
            }
            int a = 0, b = num_total_logical_cpus / num_ht;
            for (int i=0; i<num_total_logical_cpus; i++) {
                if (slookup[i] == -1) {
                    fprintf(stderr, "Unseen cpu topology..\n");
                    break;
                }
                if (slookup[i] == 1) affy[a++] = i;
                else affy[b++] = i;
            }
        }
    }
#endif

    int32_t nreads = aux->actual_chunk_size/ READ_LEN + 10;

    /* All memory allocation */
    memoryAlloc(aux, w, nreads, nthreads);
    w.mmc.seed_memo = seed_memo_create();
    fprintf(stderr, "* Threads used (compute): %d\n", nthreads);

    /* pipeline using pthreads */
    ktp_t aux_;
    int p_nt = pipe_threads; // 2;
    int n_steps = 3;

    w.ref_string = aux->ref_string;
    w.fmi = aux->fmi;
    w.nreads  = nreads;
    // w.memSize = nreads;

    int pio_rc = 1;
    if (use_pipeio) {
#ifdef NUBWA_SRA
        if (aux->read_source) fprintf(stderr, "* Pipelined I/O: SRA reader + batcher + writer\n\n");
        else
#endif
        fprintf(stderr, "* Pipelined I/O: parser per input file + batcher + writer\n\n");
        pio_rc = pipeio_run(aux, opt, w, reference, in_fds
                            , named_inputs
                            );
    }
    if (pio_rc == 1) {
    aux_.n_workers = p_nt;
    aux_.n_steps = n_steps;
    aux_.shared = aux;
    aux_.index = 0;
    int pthread_ret = pthread_mutex_init(&aux_.mutex, 0);
    assert(pthread_ret == 0);
    pthread_ret = pthread_cond_init(&aux_.cv, 0);
    assert(pthread_ret == 0);

    fprintf(stderr, "* No. of pipeline threads: %d\n\n", p_nt);
    aux_.workers = (ktp_worker_t*) malloc(p_nt * sizeof(ktp_worker_t));
    assert(aux_.workers != NULL);

    for (int i = 0; i < p_nt; ++i) {
        ktp_worker_t *wr = &aux_.workers[i];
        wr->step = 0; wr->pl = &aux_; wr->data = 0;
        wr->index = aux_.index++;
        wr->i = i;
        wr->opt = opt;
        wr->w = &w;
    }

    pthread_t *ptid = (pthread_t *) calloc(p_nt, sizeof(pthread_t));
    assert(ptid != NULL);

    for (int i = 0; i < p_nt; ++i)
        if (const int error = pthread_create(&ptid[i], nullptr, ktp_worker, &aux_.workers[i]))
            fail_alignment_io("could not start pipeline worker", error);

    for (int i = 0; i < p_nt; ++i)
        if (const int error = pthread_join(ptid[i], nullptr))
            fail_alignment_io("could not join pipeline worker", error);

    pthread_ret = pthread_mutex_destroy(&aux_.mutex);
    assert(pthread_ret == 0);
    pthread_ret = pthread_cond_destroy(&aux_.cv);
    assert(pthread_ret == 0);

    free(ptid);
    free(aux_.workers);
    }
    /***** pipeline ends ******/

    fprintf(stderr, "[0000] Computation ends..\n");

    seed_memo_finish(w.mmc.seed_memo, aux->n_processed);

    /* Dealloc memory allcoated in the header section */
    free(w.chain_ar);
    free(w.regs);
    free(w.seedBuf);

    for(int l=0; l<nthreads; l++) {
        _mm_free(w.mmc.seqBufLeftRef[l*CACHE_LINE]);
        _mm_free(w.mmc.seqBufRightRef[l*CACHE_LINE]);
        _mm_free(w.mmc.seqBufLeftQer[l*CACHE_LINE]);
        _mm_free(w.mmc.seqBufRightQer[l*CACHE_LINE]);
    }

    for(int l=0; l<nthreads; l++) {
        delete w.mmc.scratch[l];
        bsw_cache_free(w.mmc.bsw[l]);   // after the workers have joined
        w.mmc.bsw[l] = NULL;
        free(w.mmc.seqPairArrayAux[l]);
        free(w.mmc.seqPairArrayLeft128[l]);
        free(w.mmc.seqPairArrayRight128[l]);
    }

    for(int l=0; l<nthreads; l++) {
        _mm_free(w.mmc.matchArray[l]);
        free(w.mmc.min_intv_ar[l]);
        free(w.mmc.query_pos_ar[l]);
        free(w.mmc.enc_qdb[l]);
        free(w.mmc.rid[l]);
        _mm_free(w.mmc.lim[l]);
    }

    return pio_rc == 2;
}

static void update_a(mem_opt_t *opt, const mem_opt_t *opt0)
{
    if (opt0->a) { // matching score is changed
        if (!opt0->b) opt->b *= opt->a;
        if (!opt0->T) opt->T *= opt->a;
        if (!opt0->o_del) opt->o_del *= opt->a;
        if (!opt0->e_del) opt->e_del *= opt->a;
        if (!opt0->o_ins) opt->o_ins *= opt->a;
        if (!opt0->e_ins) opt->e_ins *= opt->a;
        if (!opt0->zdrop) opt->zdrop *= opt->a;
        if (!opt0->pen_clip5) opt->pen_clip5 *= opt->a;
        if (!opt0->pen_clip3) opt->pen_clip3 *= opt->a;
        if (!opt0->pen_unpaired) opt->pen_unpaired *= opt->a;
    }
}

static void usage(const mem_opt_t *opt)
{
    fprintf(stderr, "Usage: bwa-mem2 mem [options] <idxbase> <in1.fq> [in2.fq]\n");
    fprintf(stderr, "Options:\n");
    fprintf(stderr, "  Algorithm options:\n");
    fprintf(stderr, "    -o STR        Output file name\n");
    fprintf(stderr, "    -t INT        number of threads [%d]\n", opt->n_threads);
    fprintf(stderr, "    -k INT        minimum seed length [%d]\n", opt->min_seed_len);
    fprintf(stderr, "    -w INT        band width for banded alignment [%d]\n", opt->w);
    fprintf(stderr, "    -d INT        off-diagonal X-dropoff [%d]\n", opt->zdrop);
    fprintf(stderr, "    -r FLOAT      look for internal seeds inside a seed longer than {-k} * FLOAT [%g]\n", opt->split_factor);
    fprintf(stderr, "    -y INT        seed occurrence for the 3rd round seeding [%ld]\n", (long)opt->max_mem_intv);
    fprintf(stderr, "    -c INT        skip seeds with more than INT occurrences [%d]\n", opt->max_occ);
    fprintf(stderr, "    -D FLOAT      drop chains shorter than FLOAT fraction of the longest overlapping chain [%.2f]\n", opt->drop_ratio);
    fprintf(stderr, "    -W INT        discard a chain if seeded bases shorter than INT [0]\n");
    fprintf(stderr, "    -m INT        perform at most INT rounds of mate rescues for each read [%d]\n", opt->max_matesw);
    fprintf(stderr, "    -S            skip mate rescue\n");
    fprintf(stderr, "    -o            output file name missing\n");
    fprintf(stderr, "    -P            skip pairing; mate rescue performed unless -S also in use\n");
    fprintf(stderr, "Scoring options:\n");
    fprintf(stderr, "   -A INT        score for a sequence match, which scales options -TdBOELU unless overridden [%d]\n", opt->a);
    fprintf(stderr, "   -B INT        penalty for a mismatch [%d]\n", opt->b);
    fprintf(stderr, "   -O INT[,INT]  gap open penalties for deletions and insertions [%d,%d]\n", opt->o_del, opt->o_ins);
    fprintf(stderr, "   -E INT[,INT]  gap extension penalty; a gap of size k cost '{-O} + {-E}*k' [%d,%d]\n", opt->e_del, opt->e_ins);
    fprintf(stderr, "   -L INT[,INT]  penalty for 5'- and 3'-end clipping [%d,%d]\n", opt->pen_clip5, opt->pen_clip3);
    fprintf(stderr, "   -U INT        penalty for an unpaired read pair [%d]\n", opt->pen_unpaired);
//  fprintf(stderr, "   -x STR        read type. Setting -x changes multiple parameters unless overriden [null]\n");
//  fprintf(stderr, "                 pacbio: -k17 -W40 -r10 -A1 -B1 -O1 -E1 -L0  (PacBio reads to ref)\n");
//  fprintf(stderr, "                 ont2d: -k14 -W20 -r10 -A1 -B1 -O1 -E1 -L0  (Oxford Nanopore 2D-reads to ref)\n");
//  fprintf(stderr, "                 intractg: -B9 -O16 -L5  (intra-species contigs to ref)\n");
    fprintf(stderr, "Input/output options:\n");
#ifdef BWAOPT_BAM
    fprintf(stderr, "   --bam[=LEVEL]  write BAM with BGZF compression level 0–12 [1]\n");
#endif
    fprintf(stderr, "   -p            smart pairing (ignoring in2.fq)\n");
    fprintf(stderr, "   -R STR        read group header line such as '@RG\\tID:foo\\tSM:bar' [null]\n");
    fprintf(stderr, "   -H STR/FILE   insert STR to header if it starts with @; or insert lines in FILE [null]\n");
    fprintf(stderr, "   -j            treat ALT contigs as part of the primary assembly (i.e. ignore <idxbase>.alt file)\n");
    fprintf(stderr, "   -5            for split alignment, take the alignment with the smallest coordinate as primary\n");
    fprintf(stderr, "   -q            don't modify mapQ of supplementary alignments\n");
    fprintf(stderr, "   -K INT        process INT input bases in each batch regardless of nThreads (for reproducibility) []\n");
    fprintf(stderr, "   -v INT        verbose level: 1=error, 2=warning, 3=message, 4+=debugging [%d]\n", bwa_verbose);
    fprintf(stderr, "   -T INT        minimum score to output [%d]\n", opt->T);
    fprintf(stderr, "   -h INT[,INT]  if there are <INT hits with score >80%% of the max score, output all in XA [%d,%d]\n", opt->max_XA_hits, opt->max_XA_hits_alt);
    fprintf(stderr, "   -a            output all alignments for SE or unpaired PE\n");
    fprintf(stderr, "   -C            append FASTA/FASTQ comment to SAM output\n");
    fprintf(stderr, "   -V            output the reference FASTA header in the XR tag\n");
    fprintf(stderr, "   -Y            use soft clipping for supplementary alignments\n");
    fprintf(stderr, "   -M            mark shorter split hits as secondary\n");
    fprintf(stderr, "   -I FLOAT[,FLOAT[,INT[,INT]]]\n");
    fprintf(stderr, "                 specify the mean, standard deviation (10%% of the mean if absent), max\n");
    fprintf(stderr, "                 (4 sigma from the mean if absent) and min of the insert size distribution.\n");
    fprintf(stderr, "                 FR orientation only. [inferred]\n");
    fprintf(stderr, "Note: Please read the man page for detailed description of the command line and options.\n");
}

int main_mem(int argc, char *argv[], const RunAlignment *run)
{
    // Calibrate the stage counters over the alignment itself.
    const auto start = std::chrono::steady_clock::now();
    const uint64_t start_ticks = __rdtsc();

    int          i, c, ignore_alt = 0, no_mt_io = 0;
    int          fixed_chunk_size          = -1;
    char        *p, *rg_line               = 0, *hdr_line = 0;
    const char  *mode                      = 0;

    mem_opt_t    *opt, opt0;
    gzFile        fp = 0, fp2 = 0;
    void         *ko = 0, *ko2 = 0;
    int           fd = -1, fd2;
    mem_pestat_t  pes[4];
    ktp_aux_t     aux;
    bool          is_o    = 0;
    const char   *output_path = nullptr;

    memset(&aux, 0, sizeof(ktp_aux_t));
    teardown::ExpandedReference reference(aux.ref_string);
    memset(pes, 0, 4 * sizeof(mem_pestat_t));
    for (i = 0; i < 4; ++i) pes[i].failed = 1;

    // opterr = 0;
    aux.fp = stdout;
    aux.opt = opt = mem_opt_init();
#ifdef BWAOPT_BAM
    if (run) aux.run_trace = &run->trace;
#endif
    memset(&opt0, 0, sizeof(mem_opt_t));

    /* Parse input arguments */
    enum { opt_bam = 256 };
    static const option long_options[] = {
        {"bam", optional_argument, nullptr, opt_bam},
        {nullptr, 0, nullptr, 0}
    };
#ifdef BWAOPT_BAM
    int bam_level = -1;
#endif
    // comment: added option '5' in the list
    while ((c = getopt_long(argc, argv, "51qpaMCSPVYjk:c:v:s:r:t:R:A:B:O:E:U:w:L:d:T:Q:D:m:I:N:W:x:G:h:y:K:X:H:o:f:", long_options, nullptr)) >= 0)
    {
        if (c == opt_bam) {
#ifdef BWAOPT_BAM
            char *end = nullptr;
            errno = 0;
            const long level = optarg ? strtol(optarg, &end, 10) : 1;
            if (optarg && (end == optarg || *end || errno == ERANGE || level < 0 || level > 12))
                err_fatal("BAM", "compression level must be an integer from 0 to 12");
            bam_level = int(level);
#else
            err_fatal("BAM", "--bam requires a build with BAM output (WITH_BAM=1, which needs libdeflate)");
#endif
        }
        else if (c == 'k') opt->min_seed_len = atoi(optarg), opt0.min_seed_len = 1;
        else if (c == '1') no_mt_io = 1;
        else if (c == 'x') mode = optarg;
        else if (c == 'w') opt->w = atoi(optarg), opt0.w = 1;
        else if (c == 'A') opt->a = atoi(optarg), opt0.a = 1, assert(opt->a >= INT_MIN && opt->a <= INT_MAX);
        else if (c == 'B') opt->b = atoi(optarg), opt0.b = 1, assert(opt->b >= INT_MIN && opt->b <= INT_MAX);
        else if (c == 'T') opt->T = atoi(optarg), opt0.T = 1, assert(opt->T >= INT_MIN && opt->T <= INT_MAX);
        else if (c == 'U')
            opt->pen_unpaired = atoi(optarg), opt0.pen_unpaired = 1, assert(opt->pen_unpaired >= INT_MIN && opt->pen_unpaired <= INT_MAX);
        else if (c == 't') {
            // Stock has no upper cap despite its fixed profiling arrays.
            errno = 0;
            long threads = strtol(optarg, nullptr, 10);
            if (errno == ERANGE || threads > MAX_THREADS) {
                fprintf(stderr, "Error: number of threads must not exceed %d\n", MAX_THREADS);
                exit(EXIT_FAILURE);
            }
            opt->n_threads = threads > 1 ? int(threads) : 1;
        }
        else if (c == 'o' || c == 'f')
        {
            is_o = 1;
            output_path = optarg;
            aux.fp = fopen(output_path, "w");
            if (aux.fp == NULL) {
                fprintf(stderr, "Error: can't open %s input file\n", optarg);
                exit(EXIT_FAILURE);
            }
            /*fclose(aux.fp);*/
        }
        else if (c == 'P') opt->flag |= MEM_F_NOPAIRING;
        else if (c == 'a') opt->flag |= MEM_F_ALL;
        else if (c == 'p') opt->flag |= MEM_F_PE | MEM_F_SMARTPE;
        else if (c == 'M') opt->flag |= MEM_F_NO_MULTI;
        else if (c == 'S') opt->flag |= MEM_F_NO_RESCUE;
        else if (c == 'Y') opt->flag |= MEM_F_SOFTCLIP;
        else if (c == 'V') opt->flag |= MEM_F_REF_HDR;
        else if (c == '5') opt->flag |= MEM_F_PRIMARY5 | MEM_F_KEEP_SUPP_MAPQ; // always apply MEM_F_KEEP_SUPP_MAPQ with -5
        else if (c == 'q') opt->flag |= MEM_F_KEEP_SUPP_MAPQ;
        else if (c == 'c') opt->max_occ = atoi(optarg), opt0.max_occ = 1;
        else if (c == 'd') opt->zdrop = atoi(optarg), opt0.zdrop = 1;
        else if (c == 'v') bwa_verbose = atoi(optarg);
        else if (c == 'j') ignore_alt = 1;
        else if (c == 'r')
            opt->split_factor = atof(optarg), opt0.split_factor = 1.;
        else if (c == 'D') opt->drop_ratio = atof(optarg), opt0.drop_ratio = 1.;
        else if (c == 'm') opt->max_matesw = atoi(optarg), opt0.max_matesw = 1;
        else if (c == 's') opt->split_width = atoi(optarg), opt0.split_width = 1;
        else if (c == 'G')
            opt->max_chain_gap = atoi(optarg), opt0.max_chain_gap = 1;
        else if (c == 'N')
            opt->max_chain_extend = atoi(optarg), opt0.max_chain_extend = 1;
        else if (c == 'W')
            opt->min_chain_weight = atoi(optarg), opt0.min_chain_weight = 1;
        else if (c == 'y')
            opt->max_mem_intv = atol(optarg), opt0.max_mem_intv = 1;
        else if (c == 'C') aux.copy_comment = 1;
        else if (c == 'K') fixed_chunk_size = atoi(optarg);
        else if (c == 'X') opt->mask_level = atof(optarg);
        else if (c == 'h')
        {
            opt0.max_XA_hits = opt0.max_XA_hits_alt = 1;
            opt->max_XA_hits = opt->max_XA_hits_alt = strtol(optarg, &p, 10);
            if (*p != 0 && ispunct(*p) && isdigit(p[1]))
                opt->max_XA_hits_alt = strtol(p+1, &p, 10);
        }
        else if (c == 'Q')
        {
            opt0.mapQ_coef_len = 1;
            opt->mapQ_coef_len = atoi(optarg);
            opt->mapQ_coef_fac = opt->mapQ_coef_len > 0? log(opt->mapQ_coef_len) : 0;
        }
        else if (c == 'O')
        {
            opt0.o_del = opt0.o_ins = 1;
            opt->o_del = opt->o_ins = strtol(optarg, &p, 10);
            if (*p != 0 && ispunct(*p) && isdigit(p[1]))
                opt->o_ins = strtol(p+1, &p, 10);
        }
        else if (c == 'E')
        {
            opt0.e_del = opt0.e_ins = 1;
            opt->e_del = opt->e_ins = strtol(optarg, &p, 10);
            if (*p != 0 && ispunct(*p) && isdigit(p[1]))
                opt->e_ins = strtol(p+1, &p, 10);
        }
        else if (c == 'L')
        {
            opt0.pen_clip5 = opt0.pen_clip3 = 1;
            opt->pen_clip5 = opt->pen_clip3 = strtol(optarg, &p, 10);
            if (*p != 0 && ispunct(*p) && isdigit(p[1]))
                opt->pen_clip3 = strtol(p+1, &p, 10);
        }
        else if (c == 'R')
        {
            if ((rg_line = bwa_set_rg(optarg)) == 0) {
                free(opt);
                if (is_o)
                    fclose(aux.fp);
                return 1;
            }
        }
        else if (c == 'H')
        {
            if (optarg[0] != '@')
            {
                FILE *fp;
                if ((fp = fopen(optarg, "r")) != 0)
                {
                    char *buf;
                    buf = (char *) calloc(1, 0x10000);
                    assert(buf != NULL);
                    while (fgets(buf, 0xffff, fp))
                    {
                        i = strlen(buf);
                        assert(buf[i-1] == '\n');
                        buf[i-1] = 0;
                        hdr_line = bwa_insert_header(buf, hdr_line);
                    }
                    free(buf);
                    fclose(fp);
                }
            } else hdr_line = bwa_insert_header(optarg, hdr_line);
        }
        else if (c == 'I')
        {
            aux.pes0 = pes;
            pes[1].failed = 0;
            pes[1].avg = strtod(optarg, &p);
            pes[1].std = pes[1].avg * .1;
            if (*p != 0 && ispunct(*p) && isdigit(p[1]))
                pes[1].std = strtod(p+1, &p);
            pes[1].high = (int)(pes[1].avg + 4. * pes[1].std + .499);
            pes[1].low  = (int)(pes[1].avg - 4. * pes[1].std + .499);
            if (pes[1].low < 1) pes[1].low = 1;
            if (*p != 0 && ispunct(*p) && isdigit(p[1]))
                pes[1].high = (int)(strtod(p+1, &p) + .499);
            if (*p != 0 && ispunct(*p) && isdigit(p[1]))
                pes[1].low  = (int)(strtod(p+1, &p) + .499);
        }
        else {
            free(opt);
            if (is_o)
                fclose(aux.fp);
            return 1;
        }
    }

    /* Check output file name */
    if (rg_line)
    {
        hdr_line = bwa_insert_header(rg_line, hdr_line);
        free(rg_line);
    }

    if (opt->n_threads < 1) opt->n_threads = 1;
    if (optind + 2 != argc && optind + 3 != argc) {
        usage(opt);
        free(opt);
        if (is_o)
            fclose(aux.fp);
        return 1;
    }

#ifdef NUBWA_SRA
    std::unique_ptr<SraReader> sra_reader;
    const std::string input(argv[optind + 1]);
    const auto suffix = input.rfind('.');
    const bool sra_input = suffix != std::string::npos &&
        (input.compare(suffix, std::string::npos, ".sra") == 0 ||
         input.compare(suffix, std::string::npos, ".sralite") == 0);
#ifdef BWAOPT_BAM
    if (run ? run->sra : sra_input) {
#else
    if (sra_input) {
#endif
        try {
            struct stat st;
            if (stat(input.c_str(), &st) != 0 || !S_ISREG(st.st_mode))
                throw std::runtime_error("expected a local SRA file");
            if (optind + 2 != argc || (opt->flag & MEM_F_SMARTPE) || no_mt_io)
                throw std::runtime_error("SRA input takes one file with pipelined paired-end I/O");
            unsigned decode_threads = std::min(3, opt->n_threads);
            RunTrace *trace = nullptr;
#ifdef BWAOPT_BAM
            if (run) {
                decode_threads = run->decode_threads;
                trace = aux.run_trace;
            }
#endif
            sra_reader = std::make_unique<SraReader>(input.c_str(), decode_threads, aux.copy_comment, trace);
            fprintf(stderr, "[SRA] decode_threads=%u\n", decode_threads);
            aux.read_source = sra_reader.get();
            opt->flag |= MEM_F_PE;
        } catch (const std::exception &e) {
            fprintf(stderr, "[E::SRA] %s: %s\n", input.c_str(), e.what());
            free(opt);
            if (is_o) fclose(aux.fp);
            return 1;
        }
    }
#endif

    /* Further input parsing */
    if (mode)
    {
        fprintf(stderr, "WARNING: bwa-mem2 doesn't work well with long reads or contigs; please use minimap2 instead.\n");
        if (strcmp(mode, "intractg") == 0)
        {
            if (!opt0.o_del) opt->o_del = 16;
            if (!opt0.o_ins) opt->o_ins = 16;
            if (!opt0.b) opt->b = 9;
            if (!opt0.pen_clip5) opt->pen_clip5 = 5;
            if (!opt0.pen_clip3) opt->pen_clip3 = 5;
        }
        else if (strcmp(mode, "pacbio") == 0 || strcmp(mode, "pbref") == 0 || strcmp(mode, "ont2d") == 0)
        {
            if (!opt0.o_del) opt->o_del = 1;
            if (!opt0.e_del) opt->e_del = 1;
            if (!opt0.o_ins) opt->o_ins = 1;
            if (!opt0.e_ins) opt->e_ins = 1;
            if (!opt0.b) opt->b = 1;
            if (opt0.split_factor == 0.) opt->split_factor = 10.;
            if (strcmp(mode, "ont2d") == 0)
            {
                if (!opt0.min_chain_weight) opt->min_chain_weight = 20;
                if (!opt0.min_seed_len) opt->min_seed_len = 14;
                if (!opt0.pen_clip5) opt->pen_clip5 = 0;
                if (!opt0.pen_clip3) opt->pen_clip3 = 0;
            }
            else
            {
                if (!opt0.min_chain_weight) opt->min_chain_weight = 40;
                if (!opt0.min_seed_len) opt->min_seed_len = 17;
                if (!opt0.pen_clip5) opt->pen_clip5 = 0;
                if (!opt0.pen_clip3) opt->pen_clip3 = 0;
            }
        }
        else
        {
            fprintf(stderr, "[E::%s] unknown read type '%s'\n", __func__, mode);
            free(opt);
            if (is_o)
                fclose(aux.fp);
            return 1;
        }
    } else update_a(opt, &opt0);

    /* Matrix for SWA */
    bwa_fill_scmat(opt->a, opt->b, opt->mat);

    /* Load bwt2/FMI index */
    uint64_t tim = __rdtsc();

    fprintf(stderr, "* Ref file: %s\n", argv[optind]);
    aux.fmi = new FMI_search(argv[optind]);
#if BWAOPT_HAVE_CROSS_WITNESS
    cross_witness::Binding witness_binding(aux.fmi);
#endif
    aux.fmi->load_index(opt->n_threads);
    if (opt->max_mem_intv > 0)
        aux.fmi->build_pass3_table(opt->n_threads, opt->min_seed_len);
    tprof[FMI][0] += __rdtsc() - tim;

    // reading ref string from the file
    tim = __rdtsc();
    fprintf(stderr, "* Reading reference genome..\n");

    char binary_seq_file[PATH_MAX];
    strcpy_s(binary_seq_file, PATH_MAX, argv[optind]);
    strcat_s(binary_seq_file, PATH_MAX, ".0123");
    //sprintf(binary_seq_file, "%s.0123", argv[optind]);

    fprintf(stderr, "* Binary seq file = %s\n", binary_seq_file);
    FILE *fr = fopen(binary_seq_file, "r");

    if (fr == NULL) {
        fprintf(stderr, "Error: can't open %s input file\n", binary_seq_file);
        exit(EXIT_FAILURE);
    }

    int64_t rlen = 0;
#if BWAOPT_HAVE_CROSS_WITNESS
    witness_binding.begin_text(fileno(fr), opt->n_threads);
#endif
    fseek(fr, 0, SEEK_END);
    rlen = ftell(fr);
    const bool pac_requested = pac_aln::requested();
    // The fm-core builder compared this INDEX.0123 with the decoded INDEX.pac that the sidecar binds; with
    // the same file identity the comparison is not repeated.
    const bool pac_bound = pac_requested && pac_aln::available() && rlen == 2 * aux.fmi->idx->bns->l_pac &&
        fm_core::text_bound(fileno(fr), opt->n_threads);
    const bool pac_only = pac_bound || (pac_requested && pac_aln::matches_expanded(
        fileno(fr), aux.fmi->idx->pac, aux.fmi->idx->bns->l_pac, rlen, opt->n_threads));
    if (pac_requested) {
        fprintf(stderr, "[REF0123] storage=%s bytes=%ld\n",
                pac_bound ? "pac-bound" : pac_only ? "pac-validated" : "pac-fallback", rlen);
    }

    const bool map_requested = !pac_only && expanded_reference::enabled() &&
        !index_thp::requested(index_thp::ref);
    const char *map_failure = map_requested
        ? expanded_reference::try_map(reference, fr, binary_seq_file, rlen,
                                      aux.fmi->idx->bns->l_pac, aux.fmi->reference_seq_len, opt->n_threads)
        : "disabled";
    if (!pac_only && map_failure)
    {
        aux.ref_string = (uint8_t*) index_thp::allocate(index_thp::ref, rlen);
        rewind(fr);
        index_read(fr, aux.ref_string, rlen, opt->n_threads);
    }

    uint64_t timer  = __rdtsc();
    tprof[REF_IO][0] += timer - tim;

#if BWAOPT_HAVE_CROSS_WITNESS
    witness_binding.publish(fileno(fr), aux.ref_string, rlen, pac_only ? aux.fmi->idx->pac : nullptr);
#endif
    fclose(fr);
    if (map_requested) {
        if (map_failure) fprintf(stderr, "[REF0123] storage=copy reason=%s\n", map_failure);
        else fprintf(stderr, "[REF0123] storage=mmap bytes=%ld\n", rlen);
    }
    fprintf(stderr, "* Reference genome size: %ld bp\n", rlen);
    fprintf(stderr, "* Done reading reference genome !!\n\n");
    index_thp::start();

    if (ignore_alt)
        for (i = 0; i < aux.fmi->idx->bns->n_seqs; ++i)
            aux.fmi->idx->bns->anns[i].is_alt = 0;

    // Exact-read table builder runs (a certificate log): a table records
    // alignments without ALT contigs (alt=0), so ALT contigs in effect are refused.
    if (const char *cert = getenv("BWAOPT_EXACT_TABLE_CERT_LOG"); cert && *cert) {
        for (i = 0; i < aux.fmi->idx->bns->n_seqs; ++i)
            if (aux.fmi->idx->bns->anns[i].is_alt) {
                fprintf(stderr, "[E::%s] exact-table builder: the index has ALT contigs; build without them "
                        "(or with -j)\n", __func__);
                free(opt);
                if (is_o)
                    fclose(aux.fp);
                delete aux.fmi;
                return 1;
            }
    }
    // Exact-read table builder (exact_table_builder.h): single-end reads
    // generated from the reads file, the reference FASTA.
    if (const char *job = getenv("BWAOPT_EXACT_TABLE_BUILD"); job && *job) {
        const char *cert = getenv("BWAOPT_EXACT_TABLE_CERT_LOG"), *table = getenv("BWAOPT_EXACT_TABLE");
        bool other_io = optind + 2 != argc || (opt->flag & (MEM_F_PE | MEM_F_SMARTPE)) || no_mt_io;
#ifdef NUBWA_SRA
        other_io = other_io || sra_reader;
#endif
#ifdef BWAOPT_BAM
        other_io = other_io || bam_level >= 0 || run;
#endif
        std::string error;
        if (other_io)
            error = "it takes the reference FASTA as one single-end reads file, with SAM output";
        else if (!cert || !*cert)
            error = "it needs BWAOPT_EXACT_TABLE_CERT_LOG";
        else if (table && *table && strcmp(table, "0") != 0)
            error = "BWAOPT_EXACT_TABLE must be unset";
        else
            error = exact_table_build::builder().setup(job, argv[optind + 1], aux.fmi->idx->bns);
        if (!error.empty()) {
            fprintf(stderr, "[E::%s] exact-table builder: %s\n", __func__, error.c_str());
            free(opt);
            if (is_o)
                fclose(aux.fp);
            delete aux.fmi;
            return 1;
        }
    }
    /* READS file operations */
#ifdef NUBWA_SRA
    if (!sra_reader)
#endif
    {
    ko = kopen(argv[optind + 1], &fd);
	if (ko == 0) {
		fprintf(stderr, "[E::%s] fail to open file `%s'.\n", __func__, argv[optind + 1]);
        free(opt);
        if (is_o)
            fclose(aux.fp);
        delete aux.fmi;
        // kclose(ko);
        return 1;
    }
    // fp = gzopen(argv[optind + 1], "r");
    fp = gzdopen(fd, "r");
    aux.ks = kseq_init(fp);

    // PAIRED_END
    /* Handling Paired-end reads */
    aux.ks2 = 0;
    if (optind + 2 < argc) {
        if (opt->flag & MEM_F_PE) {
            fprintf(stderr, "[W::%s] when '-p' is in use, the second query file is ignored.\n",
                    __func__);
        }
        else
        {
            ko2 = kopen(argv[optind + 2], &fd2);
            if (ko2 == 0) {
                fprintf(stderr, "[E::%s] failed to open file `%s'.\n", __func__, argv[optind + 2]);
                free(opt);
                err_gzclose(fp);
                kseq_destroy(aux.ks);
                if (is_o)
                    fclose(aux.fp);
                delete aux.fmi;
                kclose(ko);
                // kclose(ko2);
                return 1;
            }
            // fp2 = gzopen(argv[optind + 2], "r");
            fp2 = gzdopen(fd2, "r");
            aux.ks2 = kseq_init(fp2);
            opt->flag |= MEM_F_PE;
            assert(aux.ks2 != 0);
        }
    }

    }

#ifdef BWAOPT_BAM
    std::unique_ptr<BgzfWriter> bam;
    BamReferenceIds bam_refs;
    if (run) aux.bam = &run->output;
    else if (bam_level >= 0) {
        bam = std::make_unique<BgzfWriter>(aux.fp, bam_level, opt->n_threads > 1 ? 2 : 1);
        aux.bam = bam.get();
        mem_out_gate(false);
    }
    if (aux.bam) {
        bam_refs = bam_write_header(*aux.bam, *aux.fmi->idx->bns, hdr_line);
        aux.bam->header_complete();
        opt->bam_refs = &bam_refs;
#ifdef BWAOPT_BAM_SORT
        if (run) opt->bam_sorter = run->sorter;
#endif
    } else
#endif
        bwa_print_sam_hdr(aux.fmi->idx->bns, hdr_line, aux.fp);

#ifdef BWAOPT_BAM
    if (aux.bam) {
        if (aux.ks) aux.ks->strict = true;
        if (aux.ks2) aux.ks2->strict = true;
    }
#endif
    if (fixed_chunk_size > 0)
        aux.task_size = fixed_chunk_size;
    else {
        //aux.task_size = 10000000 * opt->n_threads; //aux.actual_chunk_size;
        aux.task_size = opt->chunk_size * opt->n_threads; //aux.actual_chunk_size;
    }
    tprof[MISC][1] = opt->chunk_size = aux.actual_chunk_size = aux.task_size;

    tim = __rdtsc();

    /* Relay process function */
    set_alignment_output(output_path, aux.fp);
    int process_status;
    {
        int in_fds[2] = { fd, aux.ks2 ? fd2 : -1 };
        bool named_inputs = false;
        if (aux.ks2) {
            struct stat stdin_stat;
            const int stdin_status = fstat(STDIN_FILENO, &stdin_stat);
            const bool no_regular_stdin = stdin_status == 0
                ? !S_ISREG(stdin_stat.st_mode) : errno == EBADF;
            const auto ordinary_file = [&](int file) {
                if (file < 0 || file == STDIN_FILENO) return false;
                if (no_regular_stdin) return true;
                // A procfs fd path or symlink can reopen redirected stdin
                // under a different descriptor number.
                struct stat input_stat;
                return stdin_status == 0 && fstat(file, &input_stat) == 0 &&
                    (input_stat.st_dev != stdin_stat.st_dev ||
                     input_stat.st_ino != stdin_stat.st_ino);
            };
            named_inputs = ordinary_file(fd) && ordinary_file(fd2);
        }
        bool use_pipeio = pipeio_enabled(no_mt_io, aux.ks2 ? 2 : 1, in_fds);
        if (exact_table_build::builder().active() && !use_pipeio) {
            fprintf(stderr, "[E::%s] exact-table builder: the reads file must be a regular file and "
                    "BWA_IO_STOCK unset\n", __func__);
            exit(EXIT_FAILURE);
        }
#ifdef NUBWA_SRA
        if (sra_reader) {
            use_pipeio = true;
            named_inputs = true;
        }
#endif
        process_status = process(&aux, fp, fp2, no_mt_io? 1:2, use_pipeio, reference, in_fds
                , named_inputs
                );
    }

    tprof[PROCESS][0] += __rdtsc() - tim;
    if (process_status == 0 && exact_table_build::builder().active()) {
        // The build's identity does not depend on any read being aligned.
        if (!exact_table_build::builder().finish(exact_table::options_fingerprint(opt),
                                                 exact_table::pac_hash(aux.fmi->idx->pac, aux.fmi->idx->bns->l_pac)))
            process_status = 1;
        else if (FILE *log = exact_table::cert_log_file())
            fprintf(log, "#run=%s\n", exact_table_build::builder().run().c_str());
    }

    // free memory
    int32_t nt = aux.opt->n_threads;
    reference.release();
    free(hdr_line);
    free(opt);
    int first_close = Z_OK, second_close = Z_OK;
    if (aux.ks) {
        kseq_destroy(aux.ks);
#ifdef BWAOPT_BAM
        if (aux.bam) first_close = gzclose(fp);
        else
#endif
            err_gzclose(fp);
        kclose(ko);
    }
#ifdef NUBWA_SRA
    if (sra_reader)
        fprintf(stderr, "[SRA] orphans_dropped=%llu\n",
                (unsigned long long)sra_reader->dropped_orphans());
#endif
    if (aux.ks2) {
        kseq_destroy(aux.ks2);
#ifdef BWAOPT_BAM
        if (aux.bam) second_close = gzclose(fp2);
        else
#endif
            err_gzclose(fp2);
        kclose(ko2);
    }
#ifdef BWAOPT_BAM
    if (aux.bam && (aux.bam_input_failed || first_close != Z_OK || second_close != Z_OK)) {
        fprintf(stderr, "[E::BAM] malformed input, unequal mate counts or input close failure\n");
        process_status = 1;
    }
    if (bam && !process_status) bam->finish();
#else
    (void)first_close;
    (void)second_close;
#endif

    if (process_status && is_o) {
        fflush(aux.fp);
        discard_alignment_output();
    }
    set_alignment_output(nullptr, nullptr);
    const bool output_failed = aux.output_failed || ferror(aux.fp);
    const int flush_status = is_o ? fclose(aux.fp) : fflush(aux.fp);
    if (output_failed || flush_status != 0) {
#ifdef BWAOPT_BAM
        if (aux.bam) fprintf(stderr, "[E::BAM] output close failed\n");
        else
#endif
            fprintf(stderr, "[E::mem] SAM output write, flush or close failed\n");
        process_status = 1;
    }

    index_thp::finish();
    // new bwt/FMI
    delete(aux.fmi);

    /* Display runtime profiling stats */
    const auto finish = std::chrono::steady_clock::now();
    const uint64_t finish_ticks = __rdtsc();
    const std::chrono::duration<double> elapsed = finish - start;
    const uint64_t ticks = finish_ticks > start_ticks ? finish_ticks - start_ticks : 0;
    display_stats(nt, elapsed.count(), ticks);

    if (process_status == 0) exact_table::finish_cert_log();
    exact_table::counters().report();
    return process_status;
}
