#ifndef NUBWA_RUN_TRACE_H
#define NUBWA_RUN_TRACE_H

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <ctime>

struct RunTrace {
    using Clock = std::chrono::steady_clock;

    RunTrace(bool trace, bool adapt) : enabled(trace), adaptive(adapt)
    {
        if (enabled)
            fprintf(stderr, "[run-trace] monotonic_origin_ns=%lld\n",
                    (long long)std::chrono::duration_cast<std::chrono::nanoseconds>(start.time_since_epoch()).count());
    }

    uint64_t elapsed_ns() const
    {
        return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start).count();
    }

    int workers(int threads)
    {
        if (!adaptive) return threads;
        const uint64_t now = elapsed_ns();
        const uint64_t cpu = helper_cpu_ns.load(std::memory_order_relaxed);
        int reserve = 0;
        if (previous_ns && now > previous_ns) {
            // Use the previous batch interval's helper CPU time, including
            // time spent on sort spills, to estimate concurrent core demand.
            const uint64_t wall = now - previous_ns;
            reserve = std::min<uint64_t>(threads - 1, (cpu - previous_cpu_ns + wall / 2) / wall);
        }
        previous_cpu_ns = cpu;
        previous_ns = now;
        return threads - reserve;
    }

    const bool enabled;
    const bool adaptive;
    std::atomic<uint64_t> helper_cpu_ns{0};

private:
    const Clock::time_point start = Clock::now();
    uint64_t previous_ns = 0;
    uint64_t previous_cpu_ns = 0;
};

class RunStage {
public:
    RunStage(RunTrace *trace, const char *name, bool helper, int64_t item, int detail = 0)
        : trace(trace), name(name), helper(helper), detail(detail)
    {
        begin(item);
    }

    RunStage(const RunStage &) = delete;
    RunStage &operator=(const RunStage &) = delete;
    ~RunStage() { finish(); }

    void begin(int64_t id)
    {
        if (!trace || (!trace->enabled && !(helper && trace->adaptive))) return;
        item = id;
        start_ns = trace->elapsed_ns();
        cpu_start_ns = thread_cpu_ns();
        active = true;
    }

    void finish()
    {
        if (!active) return;
        const uint64_t cpu_ns = thread_cpu_ns() - cpu_start_ns;
        if (helper && trace->adaptive) trace->helper_cpu_ns.fetch_add(cpu_ns, std::memory_order_relaxed);
        if (trace->enabled)
            fprintf(stderr, "[run-stage] %s item=%lld detail=%d begin_ns=%llu end_ns=%llu caller_cpu_ns=%llu\n",
                    name, (long long)item, detail, (unsigned long long)start_ns,
                    (unsigned long long)trace->elapsed_ns(), (unsigned long long)cpu_ns);
        active = false;
    }

private:
    static uint64_t thread_cpu_ns()
    {
        timespec now{};
        clock_gettime(CLOCK_THREAD_CPUTIME_ID, &now);
        return uint64_t(now.tv_sec) * 1000000000 + now.tv_nsec;
    }

    RunTrace *const trace;
    const char *const name;
    const bool helper;
    const int detail;
    int64_t item = 0;
    uint64_t start_ns = 0, cpu_start_ns = 0;
    bool active = false;
};

#endif
