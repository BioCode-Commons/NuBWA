#ifndef BWAOPT_FIRST_BWT_H
#define BWAOPT_FIRST_BWT_H

#include "fastmap.h"
#include "teardown_overlap.h"

namespace first_bwt {

struct Progress {
    int reads = 0;
    bool bwt_full = true;
    bool prefix_aln = false;
    bool aln_full = true;
    uint64_t early_ticks = 0;
};

bool launch(int threads, void (*worker)(void*, int, int, int), void *context, int count,
            void (*after_launch)(void*) = nullptr, void *action = nullptr);
void seed_prefix(worker_t &w, const mem_opt_t *opt, int64_t processed,
                 bseq1_t *descriptors, int begin, int count, Progress &progress);
void align_before_growth(worker_t &w, bseq1_t *seqs, Progress &progress);


} // namespace first_bwt

// The original entry points remain available to stock I/O and other callers.
ktp_data_t *kt_pipeline(void *shared, int step, void *data, mem_opt_t *opt, worker_t &w,
                         teardown::ExpandedReference *final_reference_owner, first_bwt::Progress *prefix);
void mem_process_seqs(mem_opt_t *opt, int64_t processed, int n, bseq1_t *seqs, const mem_pestat_t *pes,
                      worker_t &w, teardown::ExpandedReference *final_reference_owner, first_bwt::Progress *prefix);

#endif
