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
    bool trace = false;
    uint64_t early_ticks = 0;
};

bool launch(int threads, void (*worker)(void*, int, int, int), void *context, int count,
            void (*after_launch)(void*) = nullptr, void *action = nullptr, uint64_t *worker_cpu_ns = nullptr);
void seed_prefix(worker_t &w, const mem_opt_t *opt, int64_t processed,
                 bseq1_t *descriptors, int begin, int count, Progress &progress);
void align_before_growth(worker_t &w, bseq1_t *seqs, Progress &progress);

#ifdef BWAOPT_FIRST_BWT_MARKERS
inline bool trace_enabled()
{
    const char *value = std::getenv("BWAOPT_FIRST_BWT_TRACE");
    return value && std::strcmp(value, "1") == 0;
}
inline uint64_t thread_cpu_ns()
{
    timespec t{};
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t);
    return uint64_t(t.tv_sec) * 1000000000u + t.tv_nsec;
}
inline void mark(const char *event, int begin, int end, int full, uint64_t cpu_ns = 0)
{
    std::fprintf(stderr, "[FIRST-BWT] event=%s begin=%d end=%d full=%d worker_cpu_ns=%llu time_ns=%llu\n",
        event, begin, end, full, (unsigned long long)cpu_ns, (unsigned long long)teardown::monotonic_ns());
}
#else
inline constexpr bool trace_enabled() { return false; }
inline void mark(const char *, int, int, int, uint64_t = 0) {}
#endif

} // namespace first_bwt

// The original entry points remain available to stock I/O and other callers.
ktp_data_t *kt_pipeline(void *shared, int step, void *data, mem_opt_t *opt, worker_t &w,
                         teardown::ExpandedReference *final_reference_owner, first_bwt::Progress *prefix);
void mem_process_seqs(mem_opt_t *opt, int64_t processed, int n, bseq1_t *seqs, const mem_pestat_t *pes,
                      worker_t &w, teardown::ExpandedReference *final_reference_owner, first_bwt::Progress *prefix);

#endif
