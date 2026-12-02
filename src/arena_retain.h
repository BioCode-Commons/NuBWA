/* Longer dirty-page decay for the arenas of the alignment pipeline threads.
 *
 * Batch data (reads, region arrays, chains, SAM text) is allocated by the
 * parsers and pool workers and freed a batch or two later, often by another
 * thread. With jemalloc's default 10 s dirty decay, a large part of each
 * batch's freed pages is returned to the kernel before the next batch reuses
 * them, and every reuse faults them in again. Each pipeline thread raises the
 * dirty decay of its own arena to BWAOPT_ARENA_DECAY_MS (default 60000 ms;
 * "off" keeps the allocator default). An explicit MALLOC_CONF that sets a
 * decay time takes precedence. Without jemalloc this does nothing. Allocation
 * addresses and timing are not inputs of the alignment, so the output is
 * unchanged.
 */
#ifndef NUBWA_ARENA_RETAIN_H
#define NUBWA_ARENA_RETAIN_H

#include <sys/types.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>

extern "C" int mallctl(const char *, void *, size_t *, void *, size_t) __attribute__((weak));

namespace arena_retain {

inline long decay_ms()
{
    static const long value = [] {
        const char *conf = getenv("MALLOC_CONF");
        if (conf && strstr(conf, "decay_ms")) return -2L;
        const char *s = getenv("BWAOPT_ARENA_DECAY_MS");
        if (!s || !*s) return 60000L;
        if (strcmp(s, "off") == 0) return -2L;
        char *end = nullptr;
        const long v = strtol(s, &end, 10);
        return *end || v < -1 ? -2L : v;
    }();
    return value;
}

// Applies the decay time to the calling thread's arena.
inline void thread_arena()
{
    const long decay = decay_ms();
    if (!mallctl || decay < -1) return;
    unsigned arena = 0;
    size_t size = sizeof(arena);
    if (mallctl("thread.arena", &arena, &size, nullptr, 0) != 0) return;
    char name[64];
    snprintf(name, sizeof(name), "arena.%u.dirty_decay_ms", arena);
    ssize_t value = decay;
    mallctl(name, nullptr, nullptr, &value, sizeof(value));
}

} // namespace arena_retain

#endif
