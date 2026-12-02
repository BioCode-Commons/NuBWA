#ifndef BWA_TEARDOWN_OVERLAP_H
#define BWA_TEARDOWN_OVERLAP_H

#include <cstdint>
#include "env_default.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include "index_memory.h"
#include <time.h>

namespace teardown {

inline bool overlap_enabled()
{
    return env_default_on("BWAOPT_TEARDOWN_OVERLAP");
}

inline uint64_t monotonic_ns()
{
    timespec now = {};
    clock_gettime(CLOCK_MONOTONIC, &now);
    return uint64_t(now.tv_sec) * 1000000000 + now.tv_nsec;
}

inline void release(void *allocation)
{
    index_thp::release(allocation);
}

} // namespace teardown
#endif
