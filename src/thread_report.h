/* Thread names and optional per-thread CPU reports.
 *
 * Every long-lived pipeline thread gets a name (visible in /proc/PID/task/TID/comm),
 * so an external sampler can attribute CPU to the pool workers, the parsers, the
 * batcher, the writer and the main thread. With BWAOPT_THREAD_CPU=1, each of these
 * threads prints its own rusage to stderr when it ends, and the pool also measures
 * the thread CPU clock of every task. None of this changes the output.
 */
#ifndef NUBWA_THREAD_REPORT_H
#define NUBWA_THREAD_REPORT_H

#include <pthread.h>
#include <sys/resource.h>
#include <time.h>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace thread_report {

inline bool enabled()
{
    static const bool on = [] {
        const char *s = getenv("BWAOPT_THREAD_CPU");
        return s && strcmp(s, "1") == 0;
    }();
    return on;
}

// Names are truncated to 15 bytes by the kernel.
inline void name(const char *role, int index = -1)
{
    char buf[16];
    if (index >= 0) snprintf(buf, sizeof(buf), "nubwa-%s%d", role, index);
    else snprintf(buf, sizeof(buf), "nubwa-%s", role);
    pthread_setname_np(pthread_self(), buf);
}

inline uint64_t cpu_ns()
{
    timespec t{};
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t);
    return uint64_t(t.tv_sec) * 1000000000u + uint64_t(t.tv_nsec);
}

// Prints the calling thread's rusage if reports are enabled.
inline void finish(const char *role, int index = -1)
{
    if (!enabled()) return;
    rusage r{};
    if (getrusage(RUSAGE_THREAD, &r) != 0) return;
    fprintf(stderr, "[THREAD-CPU] %s %d user %.3f sys %.3f minflt %ld majflt %ld vcsw %ld ivcsw %ld\n",
            role, index, r.ru_utime.tv_sec + r.ru_utime.tv_usec * 1e-6,
            r.ru_stime.tv_sec + r.ru_stime.tv_usec * 1e-6, r.ru_minflt, r.ru_majflt,
            r.ru_nvcsw, r.ru_nivcsw);
}

// Minor faults by pipeline phase (BWAOPT_THREAD_CPU=1): each scope adds the
// calling thread's minflt delta to its phase.
enum FaultPhase {
    FP_TASK_BWT, FP_TASK_ALN, FP_TASK_PASS, FP_TASK_SAM,
    FP_BWT_SMEM, FP_BWT_CHAIN, FP_ALN_BSW, FP_ALN_POST, FP_SAM_PRE, FP_SAM_KSW, FP_SAM_POST,
    FP_COUNT
};
inline const char *const fault_phase_names[FP_COUNT] = {
    "task_BWT", "task_ALN", "task_PASS", "task_SAM",
    "BWT_smem", "BWT_chain_seeds", "ALN_bsw", "ALN_post_unused", "SAM_pre", "SAM_mate_sw", "SAM_post"};
inline std::atomic<long> fault_phase[FP_COUNT];

inline long thread_minflt()
{
    rusage r{};
    return getrusage(RUSAGE_THREAD, &r) == 0 ? r.ru_minflt : 0;
}

struct FaultScope {
    int phase;
    long start;
    explicit FaultScope(int p) : phase(p), start(enabled() ? thread_minflt() : -1) {}
    ~FaultScope() {
        if (start >= 0) fault_phase[phase].fetch_add(thread_minflt() - start, std::memory_order_relaxed);
    }
    FaultScope(const FaultScope &) = delete;
    FaultScope &operator=(const FaultScope &) = delete;
};

inline long fault_begin() { return enabled() ? thread_minflt() : -1; }
inline long fault_end(int phase, long start)
{
    if (start < 0) return -1;
    const long now = thread_minflt();
    fault_phase[phase].fetch_add(now - start, std::memory_order_relaxed);
    return now;
}

inline void print_fault_phases()
{
    if (!enabled()) return;
    fprintf(stderr, "[FAULT-PHASE]");
    for (int i = 0; i < FP_COUNT; ++i)
        fprintf(stderr, " %s %ld", fault_phase_names[i], fault_phase[i].load(std::memory_order_relaxed));
    fprintf(stderr, "\n");
}

// Names the calling thread and reports its rusage when it leaves the scope.
struct Scope {
    const char *role;
    int index;
    explicit Scope(const char *r, int i = -1) : role(r), index(i) { name(r, i); }
    ~Scope() { finish(role, index); }
    Scope(const Scope &) = delete;
    Scope &operator=(const Scope &) = delete;
};

} // namespace thread_report

#endif
