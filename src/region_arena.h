/* Region, chain and overflow seed arrays that cross threads: allocated
 * and freed without the thread cache.
 *
 * Each read's surviving region array (mem_kernel2_core) and its chain and
 * overflow seed arrays (mem_chain_seeds) are allocated by one worker and
 * freed by another: the chains at the end of the block's ALN task, the
 * regions in the batch's SAM stage. Through the thread cache, a freed object
 * stays with the freeing thread and is reused for that thread's own
 * allocations, so the allocating thread's arena keeps carving new slabs
 * (fresh pages) while older ones drain and are purged: about 3 M minor
 * faults per XL run. Allocating and freeing these arrays without the thread
 * cache returns each object to the arena that allocated it, whose slabs are
 * then refilled by the same worker's next block.
 *
 * Only placement changes. The ordinary realloc and free stay valid for these
 * pointers. BWAOPT_REGION_ARENA=0, or an allocator other than jemalloc, uses
 * malloc, calloc, realloc and free.
 */
#ifndef NUBWA_REGION_ARENA_H
#define NUBWA_REGION_ARENA_H

#include <sys/types.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>

extern "C" {
int mallctl(const char *, void *, size_t *, void *, size_t) __attribute__((weak));
void *mallocx(size_t, int) __attribute__((weak));
void *rallocx(void *, size_t, int) __attribute__((weak));
void dallocx(void *, int) __attribute__((weak));
}

namespace region_arena {

constexpr int flag_tcache_none = (0 + 1) << 8;   // MALLOCX_TCACHE_NONE = MALLOCX_TCACHE(-1)

inline bool enabled()
{
    static const bool on = [] {
        if (!mallctl || !mallocx || !rallocx || !dallocx) return false;
        const char *s = getenv("BWAOPT_REGION_ARENA");
        return !(s && strcmp(s, "0") == 0);
    }();
    return on;
}

// bytes (> 0) uninitialised (malloc semantics).
inline void *alloc(size_t bytes, int tid)
{
    (void)tid;
    return enabled() ? mallocx(bytes, flag_tcache_none) : malloc(bytes);
}

// Zeroed n * size bytes (calloc semantics) for worker tid.
inline void *zalloc(size_t n, size_t size, int tid)
{
    (void)tid;
    if (enabled() && n && size) return mallocx(n * size, 0x40 /* MALLOCX_ZERO */ | flag_tcache_none);
    return calloc(n, size);
}

// realloc semantics (bytes > 0); a moved block comes from the calling thread's arena.
inline void *resize(void *p, size_t bytes, int tid)
{
    if (!p) return alloc(bytes, tid);
    return enabled() ? rallocx(p, bytes, flag_tcache_none) : realloc(p, bytes);
}

// Frees p straight into its owning arena.
inline void release(void *p)
{
    if (!p) return;
    if (enabled()) dallocx(p, flag_tcache_none);
    else free(p);
}

} // namespace region_arena

#endif
