// Long-lived index storage only: advise before any file data touches the pages.
#ifndef BWA_INDEX_MEMORY_H
#define BWA_INDEX_MEMORY_H
#include <sys/ioctl.h>
#include <sys/mman.h>
#include <fcntl.h>
#include <unistd.h>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <atomic>
#include <mutex>
#include <system_error>
#include <thread>
#include <vector>
#include <cstdint>
#include <time.h>
#include <cctype>
#include <cstring>
#if defined(__linux__) && __has_include(<linux/fs.h>)
#include <linux/fs.h>
#endif
#if defined(__linux__)
#include <sys/syscall.h>
#endif

static constexpr size_t index_huge_bytes = 2UL << 20;

static inline size_t index_rounded_bytes(size_t bytes)
{
    return bytes ? ((bytes + index_huge_bytes - 1) / index_huge_bytes) * index_huge_bytes : index_huge_bytes;
}

static inline uint64_t index_clock_ns()
{
    timespec now{};
    if (clock_gettime(CLOCK_MONOTONIC, &now)) return 0;
    return uint64_t(now.tv_sec) * 1000000000ULL + now.tv_nsec;
}

static inline void *index_malloc(size_t bytes)
{
    void *p = NULL;
    if (posix_memalign(&p, index_huge_bytes, index_rounded_bytes(bytes))) {
        fprintf(stderr, "Index allocation failed (%zu bytes)\n", bytes);
        exit(EXIT_FAILURE);
    }
    return p; // compatible with free() and _mm_free()
}

// Read-only index files mapped shared from the page cache. Every aligner on the host maps the same
// page-cache pages, which count once per host instead of once per process. A file region is mapped at an
// address congruent to its file offset modulo 2 MiB and advised MADV_HUGEPAGE before any touch: a cold read
// through such a mapping fills the page cache with 2 MiB folios, which every later congruent mapping maps
// with huge entries. Pages that are already cached in small folios stay small (tools/nubwa warm replaces
// them). Page size never changes the bytes.
namespace index_shared {

// Huge-page advice for shared index mappings, off with BWAOPT_THP=0.
inline bool huge_advice()
{
    const char *value = std::getenv("BWAOPT_THP");
    return !(value && !std::strcmp(value, "0"));
}

// Interleaves the page-cache and anonymous pages that the current thread allocates over the NUMA nodes
// the process may use, while the guard lives. Only on hosts with two or more such nodes, only when the
// thread has the default policy (an explicit numactl policy is kept), and not with
// BWAOPT_INDEX_INTERLEAVE=0. On one node it does nothing.
class Interleave {
    static constexpr size_t mask_words = 16;   // 1024 nodes
    struct Nodes {
        unsigned long mask[mask_words] = {};
        unsigned count = 0;
    };
    static const Nodes &nodes()
    {
        static const Nodes parsed = [] {
            Nodes n;
            const char *setting = std::getenv("BWAOPT_INDEX_INTERLEAVE");
            if (setting && !std::strcmp(setting, "0")) return n;
            FILE *status = std::fopen("/proc/self/status", "re");
            if (!status) return n;
            char line[8192];
            while (std::fgets(line, sizeof(line), status)) {
                if (std::strncmp(line, "Mems_allowed_list:", 18)) continue;
                for (char *at = line + 18; *at;) {
                    while (*at == ' ' || *at == '\t' || *at == ',') ++at;
                    if (!std::isdigit((unsigned char)*at)) break;
                    char *end;
                    const unsigned long first = std::strtoul(at, &end, 10);
                    unsigned long last = first;
                    if (*end == '-') last = std::strtoul(end + 1, &end, 10);
                    for (unsigned long node = first; node <= last && node < mask_words * 64; ++node) {
                        n.mask[node / 64] |= 1UL << (node % 64);
                        ++n.count;
                    }
                    at = end;
                }
                break;
            }
            std::fclose(status);
            return n;
        }();
        return parsed;
    }
    bool active_ = false;

public:
    Interleave()
    {
#if defined(__linux__) && defined(SYS_set_mempolicy) && defined(SYS_get_mempolicy)
        const Nodes &n = nodes();
        if (n.count < 2) return;
        int mode = -1;
        if (syscall(SYS_get_mempolicy, &mode, nullptr, 0UL, nullptr, 0UL) || mode != 0 /* MPOL_DEFAULT */) return;
        active_ = syscall(SYS_set_mempolicy, 3 /* MPOL_INTERLEAVE */, n.mask, mask_words * 64UL) == 0;
#endif
    }
    ~Interleave()
    {
#if defined(__linux__) && defined(SYS_set_mempolicy)
        if (active_) syscall(SYS_set_mempolicy, 0 /* MPOL_DEFAULT */, nullptr, 0UL);
#endif
    }
    Interleave(const Interleave &) = delete;
    Interleave &operator=(const Interleave &) = delete;
};

// A read-only shared mapping of [offset, offset + bytes) of a file: munmap(base, length) releases it, and
// data points at the byte at offset.
struct Map {
    void *base = nullptr;
    size_t length = 0;
    const uint8_t *data = nullptr;
    size_t bytes = 0;
};

// Maps the file region at an address congruent to its offset modulo 2 MiB, with MADV_HUGEPAGE advice when
// huge is set. Returns an empty Map if the region cannot be mapped.
inline Map map(int fd, uint64_t offset, size_t bytes, bool huge)
{
    Map result;
    const long page_size = sysconf(_SC_PAGESIZE);
    if (fd < 0 || !bytes || page_size <= 0) return result;
    const uint64_t page = uint64_t(page_size);
    const uint64_t first = offset & ~(page - 1);
    const size_t delta = size_t(offset - first);
    if (bytes > SIZE_MAX - delta - 2 * index_huge_bytes) return result;
    const size_t length = delta + bytes;
    const size_t span = (length + page - 1) & ~size_t(page - 1);
    const size_t reserve_bytes = span + index_huge_bytes;
    void *reserve = mmap(nullptr, reserve_bytes, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
    if (reserve == MAP_FAILED) return result;
    const uintptr_t low = uintptr_t(reserve), skew = uintptr_t(first % index_huge_bytes);
    uintptr_t at = (low & ~(uintptr_t(index_huge_bytes) - 1)) + skew;
    if (at < low) at += index_huge_bytes;
    void *mapped = mmap(reinterpret_cast<void *>(at), length, PROT_READ, MAP_SHARED | MAP_FIXED, fd, off_t(first));
    if (mapped == MAP_FAILED) {
        munmap(reserve, reserve_bytes);
        return result;
    }
    // Return the unused ends of the reservation.
    if (at > low) munmap(reserve, at - low);
    if (low + reserve_bytes > at + span) munmap(reinterpret_cast<void *>(at + span), low + reserve_bytes - at - span);
    // Unsupported advice is optional and must not fail a valid mapping.
    if (huge) madvise(mapped, length, MADV_HUGEPAGE);
    result.base = mapped;
    result.length = length;
    result.data = static_cast<const uint8_t *>(mapped) + delta;
    result.bytes = bytes;
    return result;
}

// Faults in [data, data + bytes) of a mapping on up to `threads` workers in 2 MiB chunks.
inline bool populate(const void *data, size_t bytes, int threads)
{
#ifdef MADV_POPULATE_READ
    const uintptr_t first = uintptr_t(data) & ~uintptr_t(4095);
    const uintptr_t last = uintptr_t(data) + bytes;
    const uintptr_t start = first & ~(uintptr_t(index_huge_bytes) - 1);
    const size_t chunks = (last - start + index_huge_bytes - 1) / index_huge_bytes;
    const size_t workers = std::max<size_t>(1, std::min<size_t>(chunks, size_t(std::max(threads, 1))));
    std::atomic<size_t> next(0);
    std::atomic<bool> ok(true);
    auto work = [&]() {
        Interleave interleave;
        for (size_t chunk; (chunk = next.fetch_add(1)) < chunks && ok.load(std::memory_order_relaxed);) {
            const uintptr_t from = std::max(first, start + chunk * index_huge_bytes);
            const uintptr_t to = std::min(last, start + (chunk + 1) * index_huge_bytes);
            if (from < to && madvise(reinterpret_cast<void *>(from), to - from, MADV_POPULATE_READ)) ok = false;
        }
    };
    std::vector<std::thread> pool;
    try {
        for (size_t worker = 1; worker < workers; ++worker) pool.emplace_back(work);
    } catch (const std::system_error &) {
        // Fewer workers only reduce parallelism.
    }
    work();
    for (auto &thread : pool) thread.join();
    return ok;
#else
    (void)data; (void)bytes; (void)threads;
    return true;
#endif
}

} // namespace index_shared

// Huge-page backing for long-lived index structures (BWAOPT_THP).
//
// Each opted-in structure gets its own anonymous mapping, aligned to 2 MiB and
// fenced by PROT_NONE guards so that it is a separate VMA. The loader advises
// MADV_HUGEPAGE before the first touch and fills the pages with the same bytes
// the ordinary loader reads. Huge-page faults run under a time budget; once the
// budget is spent the rest of the structure loads on ordinary pages. A
// background thread then promotes small ranges with MADV_COLLAPSE while
// alignment runs. Page size never changes the bytes, so the alignment output
// is the same by construction.
namespace index_thp {

enum Region : unsigned { cp, tsa, rp, ref, p3, region_count };

inline const char *region_name(unsigned region)
{
    static const char *const names[region_count] = {"cp", "tsa", "rp", "ref", "p3"};
    return region < region_count ? names[region] : "?";
}

struct Settings {
    unsigned mask = 0;            // regions with huge-page backing
    bool ordinary_huge = false;   // BWAOPT_THP=1 also advises every other index read
    uint64_t budget_ns_per_gib = 250000000;
    bool collapse = true;
    bool smaps = false;           // cross-check coverage against smaps (walks every mapping)
    bool load_collapse = true;    // loaders retry chunks whose fault fell back, within the budget
    unsigned loaders = 16;
    unsigned order[region_count] = {cp, p3, rp, tsa, ref};
    unsigned order_count = region_count;
    unsigned give_up_after = 8;   // consecutive ENOMEM collapses on a fragmented host
};

inline int region_from_name(const char *name, size_t length)
{
    for (unsigned region = 0; region < region_count; ++region)
        if (std::strlen(region_name(region)) == length && !std::strncmp(name, region_name(region), length))
            return int(region);
    return -1;
}

// The default when BWAOPT_THP is unset: huge pages for the structures the chosen route loads, if the kernel
// offers transparent huge pages to madvise. Those are the FM checkpoints and the text-SA sidecar, or with the
// packed full suffix array (BWAOPT_FULL_INDEX) the checkpoints, the reference and the pass-3 seed table.
inline unsigned default_mask()
{
    char line[256] = {};
    FILE *enabled = std::fopen("/sys/kernel/mm/transparent_hugepage/enabled", "re");
    if (!enabled) return 0;
    const bool read = std::fgets(line, sizeof(line), enabled) != nullptr;
    std::fclose(enabled);
    if (!read || (!std::strstr(line, "[always]") && !std::strstr(line, "[madvise]"))) return 0;
    const char *full = std::getenv("BWAOPT_FULL_INDEX");
    if (full && *full && std::strcmp(full, "0") != 0) return 1u << cp | 1u << ref | 1u << p3;
    return 1u << cp | 1u << tsa;
}

inline Settings parse_settings()
{
    Settings s;
    const char *value = std::getenv("BWAOPT_THP");
    if (!value) {
        s.mask = default_mask();
    } else if (!std::strcmp(value, "1")) {
        s.ordinary_huge = true;
        s.mask = (1u << region_count) - 1;
    } else {
        for (const char *at = value; *at;) {
            const char *end = std::strchr(at, ',');
            const size_t length = end ? size_t(end - at) : std::strlen(at);
            const int region = region_from_name(at, length);
            if (region >= 0)
                s.mask |= 1u << region;
            else if (length == 5 && !std::strncmp(at, "index", 5))
                s.mask = (1u << region_count) - 1;
            else if (length && !(length == 1 && *at == '0'))
                std::fprintf(stderr, "[THP] ignoring unknown region '%.*s' in BWAOPT_THP\n", int(length), at);
            at += length + (end ? 1 : 0);
        }
    }
    if (const char *value = std::getenv("BWAOPT_THP_BUDGET_MS"))
        s.budget_ns_per_gib = uint64_t(std::strtoull(value, nullptr, 10)) * 1000000ULL;
    if (const char *value = std::getenv("BWAOPT_THP_COLLAPSE"))
        s.collapse = std::strcmp(value, "0") != 0;
    if (const char *value = std::getenv("BWAOPT_THP_SMAPS"))
        s.smaps = std::strcmp(value, "1") == 0;
    if (const char *value = std::getenv("BWAOPT_THP_LOAD_COLLAPSE"))
        s.load_collapse = std::strcmp(value, "0") != 0;
    if (const char *value = std::getenv("BWAOPT_THP_LOADERS")) {
        const long loaders = std::strtol(value, nullptr, 10);
        if (loaders >= 1 && loaders <= 64) s.loaders = unsigned(loaders);
    }
    if (const char *value = std::getenv("BWAOPT_THP_ORDER")) {
        unsigned seen = 0;
        s.order_count = 0;
        for (const char *at = value; *at;) {
            const char *end = std::strchr(at, ',');
            const size_t length = end ? size_t(end - at) : std::strlen(at);
            const int region = region_from_name(at, length);
            if (region >= 0 && !(seen & (1u << region))) {
                seen |= 1u << region;
                s.order[s.order_count++] = unsigned(region);
            }
            at += length + (end ? 1 : 0);
        }
        for (unsigned region = 0; region < region_count; ++region)
            if (!(seen & (1u << region))) s.order[s.order_count++] = region;
    }
    return s;
}

inline const Settings &settings()
{
    static const Settings parsed = parse_settings();
    return parsed;
}

inline bool requested(Region region) { return settings().mask & (1u << region); }
inline bool any_requested() { return settings().mask != 0; }

// One opted-in allocation. Blocks are never freed: the collapse thread may
// still hold a pointer after the mapping is gone, and alive is the guard.
struct Block {
    Region region;
    char *reserve = nullptr;
    size_t reserve_bytes = 0;
    char *base = nullptr;
    size_t bytes = 0;
    size_t rounded = 0;
    bool alive = true;
    bool seal_pending = false;
    bool shared = false;          // a shared file mapping from adopt(): released with munmap
    index_shared::Map map;
    std::mutex lock;
    // Load statistics.
    uint64_t load_ns = 0, fault_ns = 0, worst_fault_ns = 0, read_ns = 0;
    size_t huge_attempt_chunks = 0, small_chunks = 0, load_collapsed = 0, load_collapse_failed = 0;
    unsigned loaders = 0;
    bool budget_hit = false;
    // Collapse statistics.
    size_t already = 0, collapsed = 0, failed_again = 0, failed_nomem = 0, failed_other = 0;
    uint64_t collapse_ns = 0;
    bool collapse_done = false;
};

struct State {
    std::mutex lock;
    std::vector<Block *> blocks;
    std::thread worker;
    std::atomic<bool> stop{false};
    std::atomic<bool> worker_done{true};
    bool started = false;
    bool finished = false;
    uint64_t started_ns = 0;
};

inline State &state()
{
    static State *s = new State; // never destroyed: a detached collapse may outlive main
    return *s;
}

inline Block *find(const void *base)
{
    State &s = state();
    std::lock_guard<std::mutex> guard(s.lock);
    for (Block *block : s.blocks)
        if (block->alive && block->base == base) return block;
    return nullptr;
}

// Huge (PMD-mapped) bytes in [base, base + bytes), from the pagemap.
// Returns SIZE_MAX if the kernel does not support PAGEMAP_SCAN.
inline size_t huge_bytes(const char *base, size_t bytes)
{
#ifdef PAGEMAP_SCAN
    static const int fd = ::open("/proc/self/pagemap", O_RDONLY | O_CLOEXEC);
    if (fd < 0) return SIZE_MAX;
    page_region regions[64];
    pm_scan_arg arg{};
    arg.size = sizeof(arg);
    arg.start = uint64_t(uintptr_t(base));
    arg.end = arg.start + bytes;
    arg.vec = uint64_t(uintptr_t(regions));
    arg.vec_len = 64;
    arg.category_mask = PAGE_IS_HUGE;
    arg.return_mask = PAGE_IS_HUGE;
    size_t total = 0;
    while (arg.start < arg.end) {
        const long n = ioctl(fd, PAGEMAP_SCAN, &arg);
        if (n < 0) {
            if (errno == EINTR) continue;
            return SIZE_MAX;
        }
        for (long i = 0; i < n; ++i) total += regions[i].end - regions[i].start;
        if (arg.walk_end <= arg.start) break;
        arg.start = arg.walk_end;
    }
    return total;
#else
    (void)base; (void)bytes;
    return SIZE_MAX;
#endif
}

// AnonHugePages and Rss of the VMAs inside [base, base + bytes), from smaps.
inline bool smaps_bytes(const char *base, size_t bytes, size_t &anon_huge, size_t &rss)
{
    anon_huge = rss = 0;
    FILE *smaps = std::fopen("/proc/self/smaps", "re");
    if (!smaps) return false;
    char line[512];
    bool inside = false;
    const uintptr_t first = uintptr_t(base), last = first + bytes;
    while (std::fgets(line, sizeof(line), smaps)) {
        // VMA headers start with a lowercase hex address; field names with a capital.
        unsigned long start, end;
        if ((std::isdigit((unsigned char)line[0]) || (line[0] >= 'a' && line[0] <= 'f')) &&
            std::sscanf(line, "%lx-%lx", &start, &end) == 2) {
            inside = start >= first && end <= last;
            continue;
        }
        if (!inside) continue;
        size_t kib;
        if (std::sscanf(line, "AnonHugePages: %zu kB", &kib) == 1) anon_huge += kib << 10;
        else if (std::sscanf(line, "Rss: %zu kB", &kib) == 1) rss += kib << 10;
    }
    std::fclose(smaps);
    return true;
}

inline double gib(size_t bytes) { return double(bytes) / double(1UL << 30); }

inline void log_coverage(Block &block, const char *stage, bool with_smaps)
{
    const size_t huge = huge_bytes(block.base, block.rounded);
    const double since = state().started_ns ? (index_clock_ns() - state().started_ns) / 1e9 : 0.0;
    if (with_smaps) {
        size_t anon_huge = 0, rss = 0;
        smaps_bytes(block.base, block.rounded, anon_huge, rss);
        std::fprintf(stderr, "[THP] region=%s stage=%s bytes=%zu huge_bytes=%zu coverage=%.4f "
                     "smaps_anon_huge=%zu smaps_rss=%zu smaps_coverage=%.4f t_s=%.3f\n",
                     region_name(block.region), stage, block.bytes, huge,
                     huge == SIZE_MAX ? -1.0 : double(huge) / double(block.rounded), anon_huge, rss,
                     double(anon_huge) / double(block.rounded), since);
    } else {
        std::fprintf(stderr, "[THP] region=%s stage=%s bytes=%zu huge_bytes=%zu coverage=%.4f t_s=%.3f\n",
                     region_name(block.region), stage, block.bytes, huge,
                     huge == SIZE_MAX ? -1.0 : double(huge) / double(block.rounded), since);
    }
}

// Returns memory for one opted-in structure, or ordinary index memory when the
// region is not opted in or the mapping fails. Release either with release().
inline void *allocate(Region region, size_t bytes)
{
    if (!requested(region)) return index_malloc(bytes);
    const size_t rounded = index_rounded_bytes(bytes);
    const size_t reserve_bytes = rounded + 2 * index_huge_bytes;
    void *reserve = mmap(nullptr, reserve_bytes, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
    if (reserve == MAP_FAILED) {
        std::fprintf(stderr, "[THP] region=%s reservation failed (%s); using ordinary pages\n",
                     region_name(region), std::strerror(errno));
        return index_malloc(bytes);
    }
    // Leave at least one guard page on each side so the region is its own VMA.
    const uintptr_t page = uintptr_t(sysconf(_SC_PAGESIZE));
    const uintptr_t first = (uintptr_t(reserve) + page + index_huge_bytes - 1) & ~(uintptr_t(index_huge_bytes) - 1);
    char *base = reinterpret_cast<char *>(first);
    if (mprotect(base, rounded, PROT_READ | PROT_WRITE)) {
        std::fprintf(stderr, "[THP] region=%s mprotect failed (%s); using ordinary pages\n",
                     region_name(region), std::strerror(errno));
        munmap(reserve, reserve_bytes);
        return index_malloc(bytes);
    }
    if (madvise(base, rounded, MADV_HUGEPAGE))
        std::fprintf(stderr, "[THP] region=%s MADV_HUGEPAGE failed (%s)\n", region_name(region), std::strerror(errno));
    Block *block = new Block;
    block->region = region;
    block->reserve = static_cast<char *>(reserve);
    block->reserve_bytes = reserve_bytes;
    block->base = base;
    block->bytes = bytes;
    block->rounded = rounded;
    State &s = state();
    std::lock_guard<std::mutex> guard(s.lock);
    s.blocks.push_back(block);
    return base;
}

// Registers a shared file mapping that stands in for a structure of this region, so that release()
// unmaps it and the [THP] lines report its huge-page coverage.
inline void adopt(Region region, const index_shared::Map &map)
{
    Block *block = new Block;
    block->region = region;
    block->base = const_cast<char *>(reinterpret_cast<const char *>(map.data));
    block->bytes = map.bytes;
    block->rounded = map.bytes;
    block->shared = true;
    block->map = map;
    block->collapse_done = true;
    State &s = state();
    std::lock_guard<std::mutex> guard(s.lock);
    s.blocks.push_back(block);
}

// Frees memory from allocate(), adopt() or index_malloc().
inline void release(void *base)
{
    if (!base) return;
    Block *block = find(base);
    if (!block) {
        std::free(base);
        return;
    }
    {
        std::lock_guard<std::mutex> guard(block->lock);
        log_coverage(*block, "release", false);
        block->alive = false;
    }
    if (block->shared) munmap(block->map.base, block->map.length);
    else munmap(block->reserve, block->reserve_bytes);
}

// Makes an opted-in structure read-only once it no longer needs promotion.
// MADV_COLLAPSE skips anonymous ranges without a writable entry, so a block
// that still waits for the collapse thread is sealed by that thread.
inline bool seal(void *base, size_t bytes)
{
    (void)bytes;
    Block *block = find(base);
    if (!block || block->shared) return true; // ordinary fallback memory stays writable for free()
    std::lock_guard<std::mutex> guard(block->lock);
    if (settings().collapse && !block->collapse_done) {
        block->seal_pending = true;
        return true;
    }
    return mprotect(block->base, block->rounded, PROT_READ) == 0;
}

// Fills dst[0, bytes) from fd at offset. For an opted-in block the first touch
// of each 2 MiB chunk faults a huge page until the fault budget is spent; the
// remaining chunks then load on ordinary pages and wait for the collapse
// thread. Other memory gets the ordinary parallel read.
inline bool load(int fd, off_t offset, void *dst, size_t bytes, int nthreads)
{
    const size_t huge = index_huge_bytes;
    Block *block = find(dst);
    const size_t rounded = index_rounded_bytes(bytes);
    if (!block) {
        // Unsupported advice is optional and must not fail a valid read.
        madvise(dst, rounded, settings().ordinary_huge ? MADV_HUGEPAGE : MADV_NOHUGEPAGE);
    }
    const unsigned limit = block ? settings().loaders : 8u;
    const size_t chunks = (bytes + huge - 1) / huge;
    const unsigned nt = unsigned(std::max<size_t>(1, std::min<size_t>({size_t(std::max(nthreads, 1)), size_t(limit),
                                                                     std::max<size_t>(chunks, 1)})));
    // A nonzero setting gives every load at least 1 ms; zero loads small pages only.
    const uint64_t per_gib = settings().budget_ns_per_gib;
    const uint64_t budget_ns = block && per_gib
        ? std::max<uint64_t>(1000000, uint64_t(double(per_gib) * gib(bytes))) : 0;
    std::atomic<size_t> next(0), split(SIZE_MAX);
    std::atomic<uint64_t> fault_ns(0), worst(0), read_ns(0);
    std::atomic<size_t> attempts(0), small(0), load_collapsed(0), load_collapse_failed(0);
    const bool retry = block && settings().load_collapse;
    std::atomic<bool> failed(false), fallback(block && budget_ns == 0);
    if (block && budget_ns == 0) {
        split = 0;
        if (madvise(dst, rounded, MADV_NOHUGEPAGE)) perror("Index MADV_NOHUGEPAGE fallback");
    }
    const uint64_t began = index_clock_ns();
    std::atomic<unsigned> active(0);
    auto work = [&]() {
        struct Leave {
            std::atomic<unsigned> &count;
            ~Leave() { count.fetch_sub(1); }
        } leave{active};
        index_shared::Interleave interleave;
        for (;;) {
            const size_t chunk = next.fetch_add(1, std::memory_order_relaxed);
            if (chunk >= chunks || failed.load(std::memory_order_relaxed)) break;
            char *at = static_cast<char *>(dst) + chunk * huge;
            size_t length = std::min(huge, bytes - chunk * huge);
            if (block && !fallback.load(std::memory_order_relaxed)) {
                const uint64_t before = index_clock_ns();
                *reinterpret_cast<volatile char *>(at) = 0;
                const uint64_t elapsed = index_clock_ns() - before;
                const uint64_t total = fault_ns.fetch_add(elapsed, std::memory_order_relaxed) + elapsed;
                uint64_t seen = worst.load(std::memory_order_relaxed);
                while (elapsed > seen && !worst.compare_exchange_weak(seen, elapsed)) {}
                attempts.fetch_add(1, std::memory_order_relaxed);
                // The budget is the average fault time per loader. One slow
                // fault only consumes its share; it does not cancel the rest.
                if (total / nt > budget_ns && !fallback.exchange(true)) {
                    const size_t from = std::min(next.load(), chunks);
                    split = from;
                    if (from < chunks && madvise(static_cast<char *>(dst) + from * huge, rounded - from * huge,
                                                 MADV_NOHUGEPAGE))
                        perror("Index MADV_NOHUGEPAGE fallback");
                }
            } else if (block) {
                small.fetch_add(1, std::memory_order_relaxed);
            }
            const uint64_t before = index_clock_ns();
            off_t from = offset + off_t(chunk * huge);
            while (length) {
                const ssize_t n = pread(fd, at, length, from);
                if (n < 0 && errno == EINTR) continue;
                if (n <= 0) { failed = true; return; }
                at += n;
                from += n;
                length -= size_t(n);
            }
            read_ns.fetch_add(index_clock_ns() - before, std::memory_order_relaxed);
#ifdef MADV_COLLAPSE
            // A fault that fell back to small pages gets one synchronous
            // collapse; its time counts against the same budget.
            char *chunk_base = static_cast<char *>(dst) + chunk * huge;
            if (retry && !fallback.load(std::memory_order_relaxed) && huge_bytes(chunk_base, huge) != huge) {
                const uint64_t started = index_clock_ns();
                if (madvise(chunk_base, huge, MADV_COLLAPSE) == 0) load_collapsed.fetch_add(1);
                else load_collapse_failed.fetch_add(1);
                const uint64_t elapsed = index_clock_ns() - started;
                const uint64_t total = fault_ns.fetch_add(elapsed, std::memory_order_relaxed) + elapsed;
                if (total / nt > budget_ns && !fallback.exchange(true)) {
                    const size_t from = std::min(next.load(), chunks);
                    split = from;
                    if (from < chunks && madvise(static_cast<char *>(dst) + from * huge, rounded - from * huge,
                                                 MADV_NOHUGEPAGE))
                        perror("Index MADV_NOHUGEPAGE fallback");
                }
            }
#endif
        }
    };
    // A thread that cannot start or join only reduces parallelism: the
    // calling thread claims any chunks left, and every started worker is
    // awaited through the active count before the results are read.
    std::vector<std::thread> workers;
    for (unsigned t = 1; t < nt; ++t) {
        active.fetch_add(1);
        try {
            workers.emplace_back(work);
        } catch (const std::system_error &) {
            active.fetch_sub(1);
            break;
        }
    }
    active.fetch_add(1);
    work();
    for (auto &worker : workers) {
        try {
            worker.join();
        } catch (const std::system_error &) {
            worker.detach();
        }
    }
    while (active.load()) std::this_thread::yield();
    if (block) {
        const size_t from = split.load();
        if (from < chunks && madvise(static_cast<char *>(dst) + from * huge, rounded - from * huge, MADV_HUGEPAGE))
            perror("Index MADV_HUGEPAGE restore");
        block->load_ns = index_clock_ns() - began;
        block->fault_ns = fault_ns;
        block->worst_fault_ns = worst;
        block->read_ns = read_ns;
        block->huge_attempt_chunks = attempts;
        block->small_chunks = small;
        block->load_collapsed = load_collapsed;
        block->load_collapse_failed = load_collapse_failed;
        block->loaders = nt;
        block->budget_hit = from < chunks;
        const size_t covered = huge_bytes(block->base, block->rounded);
        std::fprintf(stderr, "[THP] region=%s stage=load bytes=%zu loaders=%u load_s=%.3f fault_s=%.3f read_s=%.3f "
                     "worst_fault_ms=%.3f budget_ms=%.1f budget_hit=%d huge_attempts=%zu small_chunks=%zu "
                     "load_collapsed=%zu load_collapse_failed=%zu huge_bytes=%zu coverage=%.4f\n",
                     region_name(block->region), bytes, nt, block->load_ns / 1e9, block->fault_ns / 1e9,
                     block->read_ns / 1e9, block->worst_fault_ns / 1e6, budget_ns / 1e6, int(block->budget_hit),
                     block->huge_attempt_chunks, block->small_chunks, block->load_collapsed,
                     block->load_collapse_failed, covered,
                     covered == SIZE_MAX ? -1.0 : double(covered) / double(block->rounded));
        if (block->budget_hit)
            std::fprintf(stderr, "* Index THP fallback: %zu/%zu bytes; slowest fault %.3f ms (budget %.3f ms)\n",
                         std::min(bytes, (chunks - from) * huge), bytes, block->worst_fault_ns / 1e6, budget_ns / 1e6);
    }
    return !failed;
}

inline void collapse_block(Block &block, uint64_t &consecutive_nomem)
{
    if (block.shared) return;   // file folios keep the size they were read with
#ifdef MADV_COLLAPSE
    const Settings &s = settings();
    const uint64_t began = index_clock_ns();
    std::vector<size_t> retry;
    const size_t chunks = block.rounded / index_huge_bytes;
    auto attempt = [&](size_t chunk, bool last) -> bool {
        std::lock_guard<std::mutex> guard(block.lock);
        if (!block.alive) return false;
        char *at = block.base + chunk * index_huge_bytes;
        if (huge_bytes(at, index_huge_bytes) == index_huge_bytes) {
            ++block.already;
            return true;
        }
        if (madvise(at, index_huge_bytes, MADV_COLLAPSE) == 0) {
            ++block.collapsed;
            consecutive_nomem = 0;
        } else if (errno == EAGAIN && !last) {
            retry.push_back(chunk);
        } else if (errno == ENOMEM) {
            ++block.failed_nomem;
            ++consecutive_nomem;
        } else if (errno == EAGAIN) {
            ++block.failed_again;
        } else {
            ++block.failed_other;
        }
        return true;
    };
    for (size_t chunk = 0; chunk < chunks; ++chunk) {
        if (state().stop.load(std::memory_order_relaxed) || consecutive_nomem >= s.give_up_after) break;
        if (!attempt(chunk, false)) break;
    }
    for (size_t chunk : retry) {
        if (state().stop.load(std::memory_order_relaxed) || consecutive_nomem >= s.give_up_after) break;
        if (!attempt(chunk, true)) break;
    }
    block.collapse_ns = index_clock_ns() - began;
#else
    (void)consecutive_nomem;
#endif
    std::lock_guard<std::mutex> guard(block.lock);
    block.collapse_done = true;
    if (!block.alive) return;
    if (block.seal_pending && mprotect(block.base, block.rounded, PROT_READ))
        perror("Index THP seal");
    block.seal_pending = false;
    std::fprintf(stderr, "[THP] region=%s stage=collapsed already=%zu collapsed=%zu eagain=%zu enomem=%zu other=%zu "
                 "collapse_s=%.3f\n", region_name(block.region), block.already, block.collapsed, block.failed_again,
                 block.failed_nomem, block.failed_other, block.collapse_ns / 1e9);
    log_coverage(block, "after_collapse", false);
}

// Logs start coverage and, unless disabled, promotes small ranges in the
// background. Call once, after the index is loaded and before alignment.
inline void start()
{
    if (!any_requested()) return;
    State &s = state();
    std::lock_guard<std::mutex> guard(s.lock);
    if (s.started) return;
    s.started = true;
    s.started_ns = index_clock_ns();
    std::vector<Block *> ordered;
    const Settings &config = settings();
    for (unsigned i = 0; i < config.order_count; ++i)
        for (Block *block : s.blocks)
            if (block->region == config.order[i]) ordered.push_back(block);
    // The pagemap walk covers only the block. The optional smaps cross-check
    // walks every mapping under mmap_lock and stalls the aligner, so it stays
    // off unless BWAOPT_THP_SMAPS=1.
    if (!config.collapse) {
        for (Block *block : ordered) {
            std::lock_guard<std::mutex> lock(block->lock);
            if (block->alive) log_coverage(*block, "start", config.smaps);
        }
        return;
    }
    s.worker_done = false;
    auto body = [ordered]() {
        struct Done {
            ~Done() { state().worker_done = true; }
        } done;
        for (Block *block : ordered) {
            std::lock_guard<std::mutex> guard(block->lock);
            if (block->alive) log_coverage(*block, "start", settings().smaps);
        }
        uint64_t consecutive_nomem = 0;
        const uint64_t began = index_clock_ns();
        for (Block *block : ordered) {
            if (state().stop.load()) break;
            collapse_block(*block, consecutive_nomem);
        }
        std::fprintf(stderr, "[THP] stage=collapse_pass seconds=%.3f gave_up=%d stopped=%d\n",
                     (index_clock_ns() - began) / 1e9, int(consecutive_nomem >= settings().give_up_after),
                     int(state().stop.load()));
    };
    // Without the thread, blocks keep the coverage they loaded with.
    try {
        s.worker = std::thread(body);
    } catch (const std::system_error &) {
        s.worker_done = true;
        std::fprintf(stderr, "[THP] collapse thread unavailable; keeping load coverage\n");
    }
}

// Stops the collapse thread and logs end coverage of the live structures.
inline void finish()
{
    State &s = state();
    std::vector<Block *> blocks;
    {
        std::lock_guard<std::mutex> guard(s.lock);
        if (!s.started || s.finished) return;
        s.finished = true;
        blocks = s.blocks;
    }
    s.stop = true;
    if (s.worker.joinable()) {
        try {
            s.worker.join();
        } catch (const std::system_error &) {
            s.worker.detach();
        }
    }
    while (!s.worker_done.load()) std::this_thread::yield();
    for (Block *block : blocks) {
        std::lock_guard<std::mutex> guard(block->lock);
        if (!block->alive) continue;
        block->collapse_done = true;
        if (!block->shared && block->seal_pending && mprotect(block->base, block->rounded, PROT_READ))
            perror("Index THP seal");
        block->seal_pending = false;
        log_coverage(*block, "end", false);
    }
}

} // namespace index_thp

// Reads bytes from the stream position into dst with several workers, then
// repositions the stream after them. pread leaves stdio state alone.
static inline void index_read(FILE *file, void *dst, size_t bytes, int nthreads)
{
    const off_t start = ftello(file);
    if (start < 0) { perror("Index ftello"); exit(EXIT_FAILURE); }
    if (!index_thp::load(fileno(file), start, dst, bytes, nthreads) || fseeko(file, start + bytes, SEEK_SET)) {
        fprintf(stderr, "Unable to read complete index array (%zu bytes)\n", bytes);
        exit(EXIT_FAILURE);
    }
}
#endif
