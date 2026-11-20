#ifndef BWA_TEARDOWN_OVERLAP_H
#define BWA_TEARDOWN_OVERLAP_H

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mm_malloc.h>
#include <time.h>

namespace teardown {

inline bool overlap_enabled()
{
    const char *value = std::getenv("BWAOPT_TEARDOWN_OVERLAP");
    return value && std::strcmp(value, "1") == 0;
}

inline bool report_enabled()
{
    static const bool enabled = [] {
        const char *value = std::getenv("BWAOPT_TEARDOWN_REPORT");
        return value && std::strcmp(value, "1") == 0;
    }();
    return enabled;
}

inline uint64_t monotonic_ns()
{
    timespec now = {};
    clock_gettime(CLOCK_MONOTONIC, &now);
    return uint64_t(now.tv_sec) * 1000000000 + now.tv_nsec;
}

inline void release(void *allocation, const char *field, const char *phase)
{
    if (!report_enabled()) {
        _mm_free(allocation);
        return;
    }
    const uint64_t begin = monotonic_ns();
    _mm_free(allocation);
    const uint64_t end = monotonic_ns();
    std::fprintf(stderr, "[TEARDOWN] release=%s phase=%s begin_ns=%llu end_ns=%llu elapsed_ns=%llu\n",
                 field, phase, (unsigned long long)begin, (unsigned long long)end,
                 (unsigned long long)(end - begin));
}

inline void joined(const char *phase, bool full)
{
    if (report_enabled())
        std::fprintf(stderr, "[TEARDOWN] joined=%s full_launch=%d time_ns=%llu\n",
                     phase, full, (unsigned long long)monotonic_ns());
}

} // namespace teardown
#endif
