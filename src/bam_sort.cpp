#include "bam_sort.h"
#include "bam_bai.h"
#include "bam_sort_budget.h"
#include "sys_compat.h"
#include "bgzf_writer.h"
#include "run_trace.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <charconv>
#include <condition_variable>
#include <cstdlib>
#include <cstring>
#include <dirent.h>
#include <fstream>
#include <future>
#include <list>
#include <mutex>
#include <new>
#include <optional>
#include <tuple>
#include <sys/mman.h>
#include <sys/resource.h>
#include <cstdint>
#include <exception>
#include <queue>
#include <stdexcept>
#include <system_error>
#include <thread>
#include <utility>
#include <vector>
#include <unistd.h>

#include <htslib/bgzf.h>
#include <htslib/hfile.h>
#include <htslib/hts.h>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include <htslib/hts_endian.h>
#include <htslib/sam.h>

extern "C" int mallctl(const char *, void *, size_t *, void *, size_t) __attribute__((weak));

namespace {

constexpr size_t max_sample_stride = 4096;
constexpr size_t samples_per_small_run = 64;
// Budget two readers per run through 4096 spills, plus each range's output.
constexpr size_t max_merge_files = 64 * (4096 + 1);
// Each merge reader holds two BGZF blocks (128 KiB), an hFILE buffer capped at merge_read_buffer_bytes and a
// record, but its address-space cost depends on the HTSlib build and the C library's allocator. A 192 KiB
// budget fit HTSlib 1.22; with the HTSlib of Ubuntu 22.04 and 24.04 and Rocky Linux 9 a merge under a 64 MiB
// limit ran out at about twice that per reader. The fan-in under an address-space limit is therefore
// budgeted at 1 MiB per reader; without such a limit this estimate is not used.
constexpr size_t merge_read_buffer_bytes = 32 << 10;
constexpr size_t merge_reader_bytes = 1 << 20;
constexpr size_t merge_worker_bytes = 10 << 20;
constexpr size_t arena_sort_workspace = 1 << 20;
constexpr size_t min_slab_size = 2 << 20;
constexpr size_t max_slab_size = 16 << 20;
// Final merge ranges per merge worker.
constexpr size_t merge_ranges_per_worker = 8;
// Smallest slice of a foreground spill written as its own run.
constexpr size_t min_spill_slice = 1 << 10;

using Bgzf = std::unique_ptr<BGZF, decltype(&bgzf_close)>;
using Header = std::unique_ptr<sam_hdr_t, decltype(&sam_hdr_destroy)>;
using BamFile = std::unique_ptr<samFile, decltype(&hts_close)>;

uint64_t coordinate_key(uint32_t tid, uint32_t pos, bool reverse)
{
    // A BAM dictionary has at most INT32_MAX references, so the top 31-bit
    // value is available for tid == -1. The position and strand need 33 bits
    // when the zero-based position is INT32_MAX.
    return (uint64_t(tid & INT32_MAX) << 33) | (uint64_t(pos + 1) << 1) | reverse;
}

uint64_t coordinate_key(const char *record)
{
    const auto *bytes = reinterpret_cast<const uint8_t *>(record);
    return coordinate_key(le_to_u32(bytes + 4), le_to_u32(bytes + 8), bytes[18] & BAM_FREVERSE);
}

size_t record_size(const char *record)
{
    return 4 + size_t(le_to_u32(reinterpret_cast<const uint8_t *>(record)));
}

struct RecordSpan {
    int32_t tid, pos;
    int64_t end;
    bool mapped;
};

RecordSpan record_span(const char *record, size_t length)
{
    const auto *bytes = reinterpret_cast<const uint8_t *>(record);
    const int32_t tid = le_to_i32(bytes + 4);
    const int32_t pos = le_to_i32(bytes + 8);
    const bool mapped = !(bytes[18] & BAM_FUNMAP);
    int64_t span = 0;
    if (mapped && tid >= 0) {
        const size_t cigar = 36 + bytes[12];
        const uint16_t count = le_to_u16(bytes + 16);
        if (cigar + 4 * size_t(count) > length) throw std::runtime_error("invalid sort run CIGAR");
        // The on-disk long-CIGAR placeholder is l_seq S, reference_span N.
        // Its reference span is the same as the operations in the CG tag.
        for (size_t i = 0; i < count; ++i) {
            const uint32_t op = le_to_u32(bytes + cigar + 4 * i);
            if (bam_cigar_type(bam_cigar_op(op)) & 2) span += bam_cigar_oplen(op);
        }
    }
    return {tid, pos, pos + std::max<int64_t>(span, 1), mapped};
}

#if defined(HTS_VERSION) && HTS_VERSION >= 101000
// Exported by HTSlib since 1.10 (its inline hwrite() calls it), but declared only inside that function.
extern "C" int hfile_set_blksize(hFILE *fp, size_t bufsiz);
#endif

Bgzf open_bgzf(const std::string &path, const char *mode)
{
#if defined(HTS_VERSION) && HTS_VERSION >= 101000
    // HTSlib sizes a file's buffer from its file system's preferred block size: often 1 MiB on NFS and 4 MiB
    // on Lustre. Merge readers are budgeted at merge_reader_bytes each, so their buffer is capped to keep a
    // wide merge within memory and address-space limits on any file system.
    if (mode[0] == 'r') {
        hFILE *handle = hopen(path.c_str(), mode);
        if (!handle) {
            const int error = errno;
            throw std::runtime_error("could not open sort run " + path + " (" + std::strerror(error) + ")");
        }
        // On failure HTSlib keeps its own buffer, which still works and only costs more memory per run.
        (void)hfile_set_blksize(handle, merge_read_buffer_bytes);
        Bgzf file(bgzf_hopen(handle, mode), bgzf_close);
        if (!file) {
            // bgzf_hopen leaves the handle to the caller on failure (HTSlib's bgzf_open closes it there too).
            const int error = errno;
            hclose_abruptly(handle);
            throw std::runtime_error("could not open sort run " + path + " (" + std::strerror(error) + ")");
        }
        return file;
    }
#endif
    Bgzf file(bgzf_open(path.c_str(), mode), bgzf_close);
    if (!file) {
        const int error = errno;
        throw std::runtime_error("could not open sort run " + path + " (" + std::strerror(error) + ")");
    }
    return file;
}

void write_bgzf(BGZF *file, const char *data, size_t length)
{
    if (bgzf_write(file, data, length) != static_cast<ssize_t>(length)) {
        const int error = errno;
        throw std::runtime_error(std::string("could not write sort run (") + std::strerror(error) + ")");
    }
}

void close_bgzf(Bgzf &file)
{
    if (bgzf_close(file.release()) != 0) throw std::runtime_error("could not close sort run");
}

struct Entry {
    uint64_t key;
    size_t offset;
};

struct ArenaEntry {
    uint64_t key, ordinal;
    const char *record;

    bool operator<(const ArenaEntry &other) const
    {
        return std::tie(key, ordinal) < std::tie(other.key, other.ordinal);
    }
};

size_t arena_block_charge(size_t records)
{
    return sizeof(void *) + records * (2 * sizeof(ArenaEntry) + sizeof(uint8_t));
}

struct ArenaBlock {
    // A nonzero size prefix instead identifies an owned encode buffer.
    size_t spill_bytes;
    ArenaBlock *next;
    struct ArenaSlab *slab;
    size_t ordinal;
    size_t bytes, records;

    const char *data() const { return reinterpret_cast<const char *>(this + 1); }
};

// Released slabs of the standard size stay mapped for reuse, so a refilled
// arena does not fault its pages in again. A cached slab keeps its charge, so
// charged and cached slabs together stay within the budget. The sorter
// evicts the cache, returning its charge, when an admission cannot reuse it.
class SlabPool {
public:
    ~SlabPool()
    {
        for (void *slab : free) munmap(slab, size.load(std::memory_order_relaxed));
    }

    // Zero disables caching.
    void set_size(size_t bytes)
    {
        std::lock_guard lock(mutex);
        size.store(bytes, std::memory_order_relaxed);
    }

    // Returns a cached slab of the standard size, still charged, or nullptr.
    void *take(size_t bytes)
    {
        if (bytes != size.load(std::memory_order_relaxed)) return nullptr;
        std::lock_guard lock(mutex);
        if (free.empty()) return nullptr;
        void *slab = free.back();
        free.pop_back();
        cached_bytes.fetch_sub(bytes, std::memory_order_relaxed);
        return slab;
    }

    bool give(void *slab, size_t bytes)
    {
        if (bytes != size.load(std::memory_order_relaxed)) return false;
        std::lock_guard lock(mutex);
        if (bytes != size.load(std::memory_order_relaxed)) return false;
        try {
            free.push_back(slab);
        } catch (const std::bad_alloc &) {
            return false;
        }
        cached_bytes.fetch_add(bytes, std::memory_order_relaxed);
        return true;
    }

    // Unmaps the cached slabs and returns the bytes whose charge they held.
    size_t clear()
    {
        std::lock_guard lock(mutex);
        size_t bytes = 0;
        for (void *slab : free) {
            if (munmap(slab, size.load(std::memory_order_relaxed)) == 0)
                bytes += size.load(std::memory_order_relaxed);
        }
        free.clear();
        free.shrink_to_fit();
        cached_bytes.store(0, std::memory_order_relaxed);
        return bytes;
    }

    size_t cached() const { return cached_bytes.load(std::memory_order_relaxed); }

private:
    std::mutex mutex;
    std::vector<void *> free;
    std::atomic<size_t> size{0};
    std::atomic<size_t> cached_bytes{0};
};

struct ArenaSlab {
    size_t capacity;
    std::atomic<size_t> &used;
    std::atomic<size_t> &slabs_used;
    SlabPool &pool;
    // Background spill ranges can share a slab.
    std::atomic<size_t> refs{1};

    void release()
    {
        if (refs.fetch_sub(1, std::memory_order_acq_rel) == 1) {
            auto &balance = used;
            auto &slabs = slabs_used;
            const size_t bytes = capacity;
            // A cached slab keeps its charge.
            if (!pool.give(this, bytes) && munmap(this, bytes) == 0) {
                slabs.fetch_sub(bytes, std::memory_order_relaxed);
                balance.fetch_sub(bytes, std::memory_order_relaxed);
            }
        }
    }
};

void release_block(ArenaBlock *block)
{
    auto &used = block->slab->used;
    const size_t charge = arena_block_charge(block->records);
    block->slab->release();
    used.fetch_sub(charge, std::memory_order_relaxed);
}

struct alignas(64) WorkerArena {
    ArenaSlab *slab = nullptr;
    char *next = nullptr;
    size_t available = 0;
    size_t key_credit = 0;
};

enum class ArenaFallback { none, budget, allocation };

size_t kib_in_file(const char *path, const char *field)
{
    FILE *file = fopen(path, "r");
    if (!file) return 0;
    char line[256];
    const size_t prefix = strlen(field);
    size_t value = 0;
    while (fgets(line, sizeof(line), file)) {
        if (strncmp(line, field, prefix) == 0) {
            sscanf(line + prefix, "%zu", &value);
            break;
        }
    }
    fclose(file);
    return value * 1024;
}

struct ProcessRss {
    size_t total;
    size_t anon_shmem;
};

ProcessRss process_rss()
{
    std::ifstream status("/proc/self/status");
    size_t rss = 0;
    std::optional<size_t> anon, shmem;
    std::string line;
    while ((!anon || !shmem) && std::getline(status, line)) {
        size_t kib;
        if (sscanf(line.c_str(), "VmRSS: %zu", &kib) == 1) rss = kib;
        else if (sscanf(line.c_str(), "RssAnon: %zu", &kib) == 1) anon = kib;
        else if (sscanf(line.c_str(), "RssShmem: %zu", &kib) == 1) shmem = kib;
    }
    return {rss * 1024, (anon && shmem ? *anon + *shmem : rss) * 1024};
}

using bam_sort_budget::headroom;
using bam_sort_budget::with_margin;

// Clean, unmapped page cache charged to the cgroup DIRECTORY (see bam_sort_budget::cgroup_headroom). PREFIX
// is "total_" for cgroup v1's hierarchical counters, whose names also differ (mapped_file, dirty, writeback).
size_t cgroup_reclaimable(const std::string &directory, const std::string &prefix)
{
    std::ifstream stat(directory + "/memory.stat");
    std::string key;
    size_t bytes, cache = 0, busy = 0;
    while (stat >> key >> bytes) {
        if (key.compare(0, prefix.size(), prefix) != 0) continue;
        const std::string name = key.substr(prefix.size());
        if (name == "active_file" || name == "inactive_file") cache += bytes;
        else if (name == "file_mapped" || name == "mapped_file" || name == "file_dirty" || name == "dirty" ||
                 name == "file_writeback" || name == "writeback") busy += bytes;
    }
    return headroom(cache, busy);
}

void log_cgroup_memory(const std::string &directory, size_t current, const std::string &prefix)
{
    std::ifstream stat(directory + "/memory.stat");
    std::string key;
    size_t bytes;
    std::optional<size_t> anon, file;
    const bool v1 = !prefix.empty();
    while ((!anon || !file) && stat >> key >> bytes) {
        if (key == (v1 ? "total_rss" : "anon")) anon = bytes;
        if (key == (v1 ? "total_cache" : "file")) file = bytes;
    }
    if (anon && file)
        fprintf(stderr, "[run] sort arena cgroup%s memory_current=%zu memory_stat_anon=%zu "
                        "memory_stat_file=%zu reclaimable_file=%zu scope=%s\n", v1 ? "_v1" : "", current, *anon,
                        *file, cgroup_reclaimable(directory, prefix), directory.c_str());
}

// The smallest headroom under the memory limits of this process's cgroup and its ancestors: cgroup v2
// (memory.max and memory.high), or the cgroup v1 memory controller (memory.limit_in_bytes) when
// /proc/self/cgroup lists one, as on many Slurm clusters. NUBWA_TEST_CGROUP_ROOT and NUBWA_TEST_PROC_CGROUP
// replace /sys/fs/cgroup and /proc/self/cgroup, for the tests.
size_t cgroup_headroom(size_t anon_shmem)
{
    const char *test_root = getenv("NUBWA_TEST_CGROUP_ROOT");
    const char *test_membership = getenv("NUBWA_TEST_PROC_CGROUP");
    const std::string root = test_root && *test_root ? test_root : "/sys/fs/cgroup";
    std::ifstream membership(test_membership && *test_membership ? test_membership : "/proc/self/cgroup");
    std::string line, v1_path, v2_path;
    bool v1 = false, v2 = false;
    while (std::getline(membership, line)) {
        const size_t first = line.find(':'), second = first == std::string::npos ? first : line.find(':', first + 1);
        if (second == std::string::npos) continue;
        const std::string controllers = "," + line.substr(first + 1, second - first - 1) + ",";
        const std::string path = line.substr(second + 1);
        if (controllers.find(",memory,") != std::string::npos && !v1) {
            v1 = true;
            v1_path = path;
        } else if (line.compare(0, 3, "0::") == 0) {
            v2 = true;
            v2_path = path;
        }
    }
    if (!v1 && !v2) return SIZE_MAX;
    std::string path = v1 ? v1_path : v2_path;
    if (!path.empty() && path.back() == '/') path.pop_back();
    const std::string base = v1 ? root + "/memory" : root;
    const std::string prefix = v1 ? "total_" : "";
    const char *usage_file = v1 ? "/memory.usage_in_bytes" : "/memory.current";
    const std::vector<const char *> limit_files = v1 ? std::vector<const char *>{"/memory.limit_in_bytes"}
                                                     : std::vector<const char *>{"/memory.max", "/memory.high"};
    const std::string scope = base + path;
    size_t remaining = SIZE_MAX;
    for (;;) {
        const std::string directory = base + path;
        size_t limit, usage;
        std::optional<size_t> current;
        if (std::ifstream(directory + usage_file) >> usage) current = usage;
        if (directory == scope && current) log_cgroup_memory(directory, *current, prefix);
        // Keep every charge except clean, unmapped page cache at each limit.
        // Mapped index pages stay charged, so the arena cannot rely on evicting
        // them to fit. File mappings charged elsewhere add no new charge here.
        // Anon and shmem RSS provide a floor for local working memory. A finite
        // limit with unreadable usage gives no arena headroom. memory.high
        // throttles the group like a limit; cgroup v1 writes "no limit" as a
        // number near 2^63.
        for (const char *file : limit_files) {
            if (std::ifstream(directory + file) >> limit && limit < (size_t(1) << 62)) {
                remaining = std::min(remaining, bam_sort_budget::cgroup_headroom(
                    limit, current, anon_shmem, cgroup_reclaimable(directory, prefix)));
            }
        }
        if (path.empty()) break;
        path.resize(path.rfind('/'));
    }
    return remaining;
}

struct ArenaBudget {
    size_t total;
    size_t slabs;
};

// The reserve covers aligner growth after this measurement, including the
// persistent pool's next batch, before arena bytes can exhaust memory.max.
ArenaBudget default_arena_budget(size_t reserve)
{
    const auto [rss, anon_shmem] = process_rss();
    const size_t vm_size = kib_in_file("/proc/self/status", "VmSize:");
    const size_t vm_peak = std::max(vm_size, kib_in_file("/proc/self/status", "VmPeak:"));
    size_t resident_headroom = cgroup_headroom(anon_shmem);
    struct rlimit limit;
    if (getrlimit(RLIMIT_RSS, &limit) == 0 && limit.rlim_cur != RLIM_INFINITY)
        resident_headroom = std::min(resident_headroom, headroom(limit.rlim_cur, rss));

    size_t retained = 0;
    uint64_t epoch = 1;
    if (mallctl && mallctl("epoch", nullptr, nullptr, &epoch, sizeof(epoch)) == 0) {
        size_t mapped, resident;
        const auto stat = [](const char *name, size_t &value) {
            size_t size = sizeof(value);
            return mallctl(name, &value, &size, nullptr, 0) == 0;
        };
        if (!stat("stats.retained", retained)) retained = 0;
        if (stat("stats.mapped", mapped) && stat("stats.resident", resident))
            fprintf(stderr, "[run] jemalloc mapped=%zu retained=%zu resident=%zu\n",
                    mapped, retained, resident);
    }

    // VmPeak measures the mapped index, workers and allocator together before
    // any slabs are mapped. Slab mmap cannot reuse jemalloc's retained space.
    // Sort keys use the allocator, so only the total budget gets that credit.
    // Leave one sixteenth of measured headroom for later growth in each case.
    const size_t available = kib_in_file("/proc/meminfo", "MemAvailable:");
    const size_t physical = std::min(resident_headroom, available ? available : SIZE_MAX);
    ArenaBudget budget{bam_sort_budget::resident_arena(physical, reserve), SIZE_MAX};
    const char *source = resident_headroom != SIZE_MAX ? "resident" : "available";
    if (getrlimit(RLIMIT_AS, &limit) == 0 && limit.rlim_cur != RLIM_INFINITY) {
        const size_t aligner = vm_peak > SIZE_MAX - reserve ? SIZE_MAX : vm_peak + reserve;
        budget.slabs = with_margin(vm_size ? headroom(limit.rlim_cur, aligner) : 0);
        const size_t remaining = vm_size ? headroom(limit.rlim_cur, headroom(aligner, retained)) : 0;
        if (resident_headroom == SIZE_MAX || std::min(budget.slabs, with_margin(remaining)) < budget.total)
            source = "address_space";
        budget.total = std::min(budget.total, with_margin(remaining));
    }
    fprintf(stderr, "[run] sort arena budget=%zu slab_limit=%zu align_rss=%zu align_vm_size=%zu "
                    "align_vm_peak=%zu allocator_retained=%zu mem_available=%zu aligner_reserve=%zu source=%s "
                    "align_anon_shmem_rss=%zu\n",
            budget.total, std::min(budget.total, budget.slabs), rss, vm_size, vm_peak, retained, available,
            reserve, source, anon_shmem);
    return budget;
}

struct Sample {
    uint64_t key;
    size_t ordinal;
    int64_t offset;
};

struct MergeBudget {
    size_t files;
    size_t address_space;

    size_t fan_in(size_t workers) const
    {
        return std::min(headroom(files / workers, 1),
                        headroom(address_space / workers, merge_worker_bytes) / merge_reader_bytes);
    }

    size_t workers_for(size_t runs, size_t requested) const
    {
        return std::min({requested, files / (runs + 1),
                         address_space / (merge_worker_bytes + merge_reader_bytes * runs)});
    }
};

std::vector<rlim_t> open_descriptors()
{
    std::unique_ptr<DIR, decltype(&closedir)> directory(opendir("/proc/self/fd"), closedir);
    if (!directory) throw std::system_error(errno, std::generic_category(), "count open merge descriptors");
    const auto own = static_cast<rlim_t>(dirfd(directory.get()));
    std::vector<rlim_t> descriptors;
    for (;;) {
        errno = 0;
        const auto *entry = readdir(directory.get());
        if (!entry) {
            if (errno) throw std::system_error(errno, std::generic_category(), "count open merge descriptors");
            break;
        }
        rlim_t fd;
        const char *name = entry->d_name;
        if (std::from_chars(name, name + strlen(name), fd).ec == std::errc{} && fd != own)
            descriptors.push_back(fd);
    }
    return descriptors;
}

MergeBudget merge_budget(size_t runs, size_t threads)
{
    constexpr size_t reserve = 32;
    size_t files = max_merge_files;
    struct rlimit limit;
    if (getrlimit(RLIMIT_NOFILE, &limit) == 0) {
        const size_t wanted = std::min(max_merge_files, std::min(max_merge_files, threads) *
                                                       std::min(max_merge_files, runs + 1));
        const auto raise_limit = [&](size_t extra) {
            const struct rlimit raised{std::min<rlim_t>(limit.rlim_max, wanted + extra), limit.rlim_max};
            if (raised.rlim_cur > limit.rlim_cur && setrlimit(RLIMIT_NOFILE, &raised) == 0)
                limit = raised;
        };
        raise_limit(reserve);
        const auto descriptors = open_descriptors();
        if (descriptors.size() > reserve) raise_limit(descriptors.size());
        // Descriptors inherited above the soft limit cannot occupy an
        // available slot below it.
        const auto open = std::count_if(descriptors.begin(), descriptors.end(),
                                        [&](rlim_t fd) { return fd < limit.rlim_cur; });
        const auto reserved = std::max<rlim_t>(open, std::min<rlim_t>(reserve, limit.rlim_cur / 2));
        files = std::min<rlim_t>(max_merge_files, headroom(limit.rlim_cur, reserved));
    }
    size_t address_space = SIZE_MAX;
    if (getrlimit(RLIMIT_AS, &limit) == 0 && limit.rlim_cur != RLIM_INFINITY) {
        // Each reader owns two BGZF block buffers, an hFILE buffer and a record.
        // Leave space per worker for its stack and output and index buffers.
        const size_t used = kib_in_file("/proc/self/status", "VmSize:");
        if (used) address_space = headroom(limit.rlim_cur, used);
    }
    return {files, address_space};
}

struct Run {
    explicit Run(std::string path = {}, size_t records = 0) : path(std::move(path))
    {
        // Cover small spills across their full coordinate span while keeping
        // the sampling interval a power of two.
        const size_t target = records / samples_per_small_run;
        while (stride < max_sample_stride && stride * 2 <= target) stride *= 2;
    }

    std::string path;
    std::vector<Sample> samples;
    size_t stride = 1;
    size_t count = 0;
    const ArenaEntry *arena = nullptr;

    void sample(uint64_t key, BGZF *file)
    {
        if ((count & (stride - 1)) == 0)
            samples.push_back({key, count, file ? bgzf_tell(file) : 0});
        ++count;
    }
};

using MergeKey = std::tuple<uint64_t, size_t, size_t>;
using Cut = std::optional<MergeKey>;

std::vector<Cut> plan_ranges(const std::vector<Run> &runs, size_t partitions)
{
    struct WeightedKey {
        MergeKey key;
        size_t count;
    };
    std::vector<WeightedKey> keys;
    size_t total = 0;
    for (size_t r = 0; r < runs.size(); ++r) {
        const auto &run = runs[r];
        total += run.count;
        for (const auto &sample : run.samples)
            keys.push_back({{sample.key, r, sample.ordinal},
                            std::min(run.stride, run.count - sample.ordinal)});
    }
    std::sort(keys.begin(), keys.end(), [](const auto &a, const auto &b) { return a.key < b.key; });

    // Attribute the records through the next sample to each sampled key.
    // Repeated cuts are allowed when a single sample covers several targets.
    std::vector<Cut> cuts(partitions + 1);
    size_t sample = 0, passed = 0;
    for (size_t r = 1; r < partitions && !keys.empty(); ++r) {
        const size_t target = (total / partitions) * r + (total % partitions) * r / partitions;
        while (passed + keys[sample].count <= target) passed += keys[sample++].count;
        cuts[r] = keys[sample].key;
    }
    return cuts;
}

struct Cursor {
    Cursor(const Run &run, size_t number, const Cut &lower,
           const std::vector<char> &data, const std::vector<Entry> &entries)
        : run(run), number(number), data(data), entries(entries)
    {
        if (!run.path.empty()) file = open_bgzf(run.path, "r");
        if (lower) {
            auto sample = std::upper_bound(run.samples.begin(), run.samples.end(), *lower,
                [&](const MergeKey &key, const Sample &s) {
                    return key < MergeKey{s.key, number, s.ordinal};
                });
            if (sample != run.samples.begin()) {
                --sample;
                ordinal = sample->ordinal;
                if (file && bgzf_seek(file.get(), sample->offset, SEEK_SET) < 0)
                    throw std::runtime_error("could not seek to sort range");
            }
        }
    }

    bool next()
    {
        if (ordinal == run.count) return false;
        if (file) {
            char length[4];
            if (bgzf_read(file.get(), length, sizeof(length)) != sizeof(length))
                throw std::runtime_error("could not read sort run record size");
            const size_t size = record_size(length);
            if (size < 36 || size > size_t(INT32_MAX) + 4)
                throw std::runtime_error("invalid sort run record size");
            buffer.resize(size);
            std::copy_n(length, sizeof(length), buffer.data());
            if (bgzf_read(file.get(), buffer.data() + 4, size - 4) != ssize_t(size - 4))
                throw std::runtime_error("could not read sort run record");
            record = buffer.data();
            key = {coordinate_key(record), number, ordinal};
        } else if (run.arena) {
            const auto &entry = run.arena[ordinal];
            record = entry.record;
            key = {entry.key, number, ordinal};
        } else {
            const auto &entry = entries[ordinal];
            record = data.data() + entry.offset;
            key = {entry.key, number, ordinal};
        }
        ++ordinal;
        return true;
    }

    const Run &run;
    size_t number;
    const std::vector<char> &data;
    const std::vector<Entry> &entries;
    Bgzf file{nullptr, bgzf_close};
    std::vector<char> buffer;
    size_t ordinal = 0;
    const char *record = nullptr;
    MergeKey key{};
};

template <class Write>
void merge_runs(const std::vector<Run> &runs, size_t begin, size_t end,
                const std::vector<char> &data, const std::vector<Entry> &entries,
                const Cut &lower, const Cut &upper, Write write)
{
    if (lower && lower == upper) return;

    // The serial heap orders by coordinate (including strand) and run index,
    // consuming each run in sequence. Adding the ordinal makes that exact
    // order total. The half-open ranges partition it, so concatenation keeps
    // ties in serial order even if a cut falls between equal keys in one run.
    // Intermediate merges consume consecutive groups in that same order,
    // and the last in-memory chunk follows every earlier spill.
    std::vector<Cursor> cursors;
    cursors.reserve(end - begin);
    for (size_t i = begin; i < end; ++i) cursors.emplace_back(runs[i], i, lower, data, entries);
    const auto later = [&](size_t a, size_t b) {
        const auto &ka = cursors[a].key, &kb = cursors[b].key;
        // Only one record per run can be in the heap.
        return std::tie(std::get<0>(ka), std::get<1>(ka)) >
               std::tie(std::get<0>(kb), std::get<1>(kb));
    };
    std::priority_queue<size_t, std::vector<size_t>, decltype(later)> pending(later);
    for (size_t i = 0; i < cursors.size(); ++i) {
        auto &cursor = cursors[i];
        while (cursor.next()) {
            if (lower && cursor.key < *lower) continue;
            if (!upper || cursor.key < *upper) pending.push(i);
            break;
        }
    }
    while (!pending.empty()) {
        const size_t i = pending.top();
        pending.pop();
        auto &cursor = cursors[i];
        write(cursor.key, cursor.record, record_size(cursor.record));
        if (cursor.next() && (!upper || cursor.key < *upper)) pending.push(i);
    }
}

Header sorted_header(const std::string &serialized)
{
    if (serialized.size() < 12) throw std::runtime_error("missing sort input BAM header");
    const auto *bytes = reinterpret_cast<const uint8_t *>(serialized.data());
    const size_t text_length = le_to_u32(bytes + 4);
    if (text_length > serialized.size() - 12) throw std::runtime_error("invalid sort input BAM header");
    Header header(sam_hdr_parse(text_length, serialized.data() + 8), sam_hdr_destroy);
    if (!header) throw std::runtime_error("could not parse sort input BAM header");
    const int hd = sam_hdr_count_lines(header.get(), "HD");
    const int status = hd > 0
        ? sam_hdr_update_line(header.get(), "HD", nullptr, nullptr, "SO", "coordinate", nullptr)
        : sam_hdr_add_line(header.get(), "HD", "VN", "1.6", "SO", "coordinate", nullptr);
    if (hd < 0 || status != 0) throw std::runtime_error("could not set BAM sort order");
    return header;
}

size_t split_at(size_t count, size_t parts, size_t part)
{
    return (count / parts) * part + (count % parts) * part / parts;
}

template<class Work>
void parallel_jobs(size_t threads, size_t jobs, const Work &work, bool allow_fewer = false)
{
    std::atomic<size_t> next{0};
    const auto worker = [&] {
        for (size_t job; (job = next.fetch_add(1, std::memory_order_relaxed)) < jobs; )
            work(job);
    };
    std::vector<std::future<void>> workers;
    const size_t active = std::min(threads, jobs);
    try {
        workers.reserve(active ? active - 1 : 0);
        for (size_t i = 1; i < active; ++i)
            workers.push_back(std::async(std::launch::async, worker));
    } catch (const std::system_error &) {
        if (!allow_fewer) throw;
    } catch (const std::bad_alloc &) {
        if (!allow_fewer) throw;
    }
    worker();
    for (auto &future : workers) future.get();
}

struct ArenaChunk {
    explicit ArenaChunk(ArenaBlock *first) : first(first) {}

    ArenaBlock *first;
    size_t blocks = 0;
    size_t records = 0;
    Run run;

    void pop()
    {
        ArenaBlock *block = first;
        first = --blocks ? block->next : nullptr;
        release_block(block);
    }

    void release()
    {
        while (blocks) pop();
    }
};

struct ArenaDrain {
    std::vector<ArenaChunk> chunks;
    // Count foreground runs before this arena, excluding all drain runs.
    size_t position = 0;
    size_t first_run = 0, blocks = 0;
    ArenaDrain *next = nullptr;
    std::exception_ptr error;
    std::atomic<bool> done{false};
};

} // namespace

struct BamSorter::State {

    State(std::string directory, size_t memory, RunTrace *trace,
          std::optional<size_t> arena_memory, int workers)
        : scratch(std::move(directory)), data_limit(memory - memory / 8),
          entry_limit(memory / 8 / sizeof(Entry)), trace(trace), arena_limit(arena_memory.value_or(0)),
          auto_budget(!arena_memory),
          arenas(arena_memory != 0 ? workers : 0), spill_workers(std::max(1, workers / 4))
    {
        data.reserve(data_limit);
        entries.reserve(entry_limit);
        set_slab_size();
    }

    ~State()
    {
        stop_drainer();
        for (auto &drain : draining)
            for (auto &chunk : drain.chunks) chunk.release();
        drop_worker_slabs();
        while (first_block) pop_block();
    }

    // No SAM block runs and the writer is between batches.
    void begin_batch()
    {
        if (auto_budget) {
            auto_budget = false;
            const auto budget = default_arena_budget(aligner_reserve);
            arena_limit = budget.total;
            slab_limit = budget.slabs;
            if (!arena_limit) arenas.clear();
            set_slab_size();
            return;
        }
        if (arenas.empty()) return;
        // This runs on a pool or writer thread entry: a failed background
        // spill is fatal here as on the writer's own spill paths.
        try {
            collect_drains();
        } catch (const std::exception &error) {
            bam_fatal("sort arena could not write a spill run: %s", error.what());
        }
        // Spill the retained arena in the background once it holds half the
        // budget, so the next batches fill the other half instead of falling
        // back to the serial spill buffer. Cached free slabs do not count.
        const size_t retained = headroom(arena_used.load(std::memory_order_relaxed), slab_pool.cached());
        if (full_drains_only || !first_block || !draining.empty() || retained < arena_limit / 2) return;
        drop_worker_slabs();
        try {
            start_drain();
        } catch (const std::system_error &) {
        } catch (const std::bad_alloc &) {
        }
    }

    // Later batches spill. Slabs released from here on are unmapped.
    void stop_arenas()
    {
        arenas.clear();
        slab_pool.set_size(0);
        evict_slabs();
    }

    // Unmaps the cached slabs and returns their charge.
    void evict_slabs()
    {
        const size_t bytes = slab_pool.clear();
        slabs_used.fetch_sub(bytes, std::memory_order_relaxed);
        arena_used.fetch_sub(bytes, std::memory_order_relaxed);
    }

    void set_slab_size()
    {
        if (arenas.empty()) return;
        // Keep unused slab tails small relative to the configured budget.
        const size_t share = arena_limit / arenas.size() / 32;
        slab_size = std::clamp(share / page_size * page_size, min_slab_size, max_slab_size);
        slab_pool.set_size(slab_size);
    }

    static bool reserve(std::atomic<size_t> &balance, size_t limit, size_t charge)
    {
        size_t used = balance.load(std::memory_order_relaxed);
        while (charge <= limit - used) {
            if (balance.compare_exchange_weak(used, used + charge, std::memory_order_relaxed))
                return true;
        }
        return false;
    }

    bool admit(WorkerArena &arena, size_t keys, size_t capacity)
    {
        const size_t limit = headroom(arena_limit, arena_sort_workspace);
        const size_t needed = headroom(keys, arena.key_credit);
        if (capacity > limit || needed > limit - capacity) return false;
        if (!capacity && !needed) return true;
        if (capacity && !reserve(slabs_used, slab_limit, capacity)) return false;

        // Reserve sort keys in chunks, and fall back to the exact charge near
        // the budget. Unused credits stay charged until the worker is reset.
        const size_t grant = needed ? std::max(needed, size_t{256} << 10) : 0;
        if (grant <= limit - capacity && reserve(arena_used, limit, capacity + grant)) {
            arena.key_credit += grant;
            return true;
        }
        if (grant != needed && reserve(arena_used, limit, capacity + needed)) {
            arena.key_credit += needed;
            return true;
        }
        if (capacity) slabs_used.fetch_sub(capacity, std::memory_order_relaxed);
        return false;
    }

    void request_fallback(ArenaFallback reason)
    {
        if (reason == ArenaFallback::allocation) {
            fallback.store(reason, std::memory_order_relaxed);
        } else {
            ArenaFallback expected = ArenaFallback::none;
            fallback.compare_exchange_strong(expected, reason, std::memory_order_relaxed);
        }
    }

    char *append_block(int worker, char *buffer, size_t bytes, size_t count)
    {
        if (fallback.load(std::memory_order_relaxed) != ArenaFallback::none) return buffer;
        constexpr size_t alignment = alignof(ArenaBlock);
        const size_t block_size = sizeof(ArenaBlock) + (bytes + alignment - 1) / alignment * alignment;
        auto &arena = arenas[worker];
        const size_t minimum = block_size <= arena.available ? 0 :
            std::max(min_slab_size, (block_size + sizeof(ArenaSlab) + page_size - 1) / page_size * page_size);
        size_t capacity = minimum ? std::max(slab_size, minimum) : 0;
        constexpr size_t key_bytes = 2 * sizeof(ArenaEntry) + sizeof(uint8_t);
        if (count > headroom(arena_limit, arena_block_charge(0)) / key_bytes) {
            request_fallback(ArenaFallback::budget);
            return buffer;
        }
        const size_t keys = arena_block_charge(count);
        // A cached slab already holds its charge. Any other admission first
        // evicts the cache if it cannot fit beside it.
        void *mapped = capacity ? slab_pool.take(capacity) : nullptr;
        if (capacity && !mapped && capacity != slab_size) evict_slabs();
        bool admitted = admit(arena, keys, mapped ? 0 : capacity);
        if (!admitted && slab_pool.cached()) {
            evict_slabs();
            admitted = admit(arena, keys, mapped ? 0 : capacity);
        }
        if (!admitted) {
            if (mapped) {
                if (munmap(mapped, capacity) == 0) {
                    slabs_used.fetch_sub(capacity, std::memory_order_relaxed);
                    arena_used.fetch_sub(capacity, std::memory_order_relaxed);
                }
                mapped = nullptr;
            }
            if (capacity == minimum || !admit(arena, keys, minimum)) {
                request_fallback(ArenaFallback::budget);
                return buffer;
            }
            capacity = minimum;
        }
        if (capacity) {
            // A private mapping can be returned immediately during recovery,
            // even if the process allocator retains virtual address ranges.
            if (!mapped) mapped = mmap(nullptr, capacity, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
            if (mapped == MAP_FAILED || mapped == nullptr) {
                if (mapped == nullptr) munmap(mapped, capacity);
                slabs_used.fetch_sub(capacity, std::memory_order_relaxed);
                arena_used.fetch_sub(capacity, std::memory_order_relaxed);
                request_fallback(ArenaFallback::allocation);
                return buffer;
            }
            if (arena.slab) arena.slab->release();
            arena.slab = new (mapped) ArenaSlab{capacity, arena_used, slabs_used, slab_pool};
            arena.next = reinterpret_cast<char *>(arena.slab + 1);
            arena.available = capacity - sizeof(ArenaSlab);
        }
        arena.key_credit -= keys;
        auto *block = new (arena.next) ArenaBlock{0, nullptr, arena.slab, 0, bytes, count};
        // Only this worker accesses the slab until the join. The drainer sees
        // it after the coordinator drops the worker's reference.
        auto &refs = arena.slab->refs;
        refs.store(refs.load(std::memory_order_relaxed) + 1, std::memory_order_relaxed);
        arena.next += block_size;
        arena.available -= block_size;
        memcpy(block + 1, buffer + sizeof(size_t), bytes);
        return reinterpret_cast<char *>(block);
    }

    void retain_block(ArenaBlock *block)
    {
        block->ordinal = arena_records;
        arena_records += block->records;
        ++arena_blocks;
        *tail = block;
        tail = &block->next;
    }

    void pop_block()
    {
        auto *block = first_block;
        first_block = block->next;
        release_block(block);
    }

    void drop_worker_slabs()
    {
        for (auto &arena : arenas) {
            if (arena.slab) arena.slab->release();
            if (arena.key_credit) arena_used.fetch_sub(arena.key_credit, std::memory_order_relaxed);
            arena = {};
        }
    }

    std::vector<const ArenaBlock *> ordered_blocks() const
    {
        std::vector<const ArenaBlock *> blocks(arena_blocks);
        size_t i = 0;
        for (auto *block = first_block; block; block = block->next) blocks[i++] = block;
        return blocks;
    }

    void log_fallback(ArenaFallback reason)
    {
        fprintf(stderr, "[run] sort arena fallback=%s retained_records=%zu reserved_bytes=%zu budget=%zu\n",
                reason == ArenaFallback::budget ? "budget" : "allocation",
                arena_records, arena_used.load(std::memory_order_relaxed), arena_limit);
    }

    void spill_arena()
    {
        RunStage stage(first_block ? trace : nullptr, "arena_drain_foreground", false, arena_blocks);
        while (first_block) {
            append(first_block->data(), first_block->bytes);
            pop_block();
        }
        reset_arena();
    }

    void reset_arena()
    {
        first_block = nullptr;
        tail = &first_block;
        arena_blocks = arena_records = 0;
    }

    void collect_drains()
    {
        while (!draining.empty() && draining.front().done.load(std::memory_order_acquire)) {
            auto &drain = draining.front();
            if (drain.error) {
                try {
                    std::rethrow_exception(drain.error);
                } catch (const std::bad_alloc &) {
                    // Seal any newer records before reusing the spill buffer
                    // for the unfinished ranges.
                    fprintf(stderr, "[run] sort arena drain allocation failed; retrying buffered spills\n");
                    spill();
                }
            }
            const size_t insert_begin = runs.size();
            for (auto &chunk : drain.chunks) {
                if (!chunk.blocks) {
                    runs.push_back(std::move(chunk.run));
                    continue;
                }
                RunStage stage(trace, "arena_drain_foreground", false, chunk.blocks);
                while (chunk.blocks) {
                    append(chunk.first->data(), chunk.first->bytes);
                    chunk.pop();
                }
                spill();
            }
            const size_t position = drain.position + collected_runs;
            std::rotate(runs.begin() + position, runs.begin() + insert_begin, runs.end());
            collected_runs += runs.size() - insert_begin;
            draining.pop_front();
        }
    }

    void drain_work()
    {
        for (;;) {
            ArenaDrain *drain;
            {
                std::unique_lock lock(drain_mutex);
                drain_ready.wait(lock, [&] { return stopping || queued; });
                if (!queued) return;
                drain = queued;
                queued = drain->next;
                if (!queued) queue_tail = &queued;
            }
            try {
                RunStage stage(trace, "arena_drain", false, drain->blocks, spill_workers);
                parallel_jobs(spill_workers, drain->chunks.size(), [&](size_t i) {
                    auto &chunk = drain->chunks[i];
                    chunk.run = spill_chunk(chunk, drain->first_run + i);
                    chunk.release();
                }, true);
            } catch (...) {
                drain->error = std::current_exception();
            }
            drain->done.store(true, std::memory_order_release);
        }
    }

    void stop_drainer()
    {
        if (!drainer.joinable()) return;
        {
            std::lock_guard lock(drain_mutex);
            stopping = true;
        }
        drain_ready.notify_one();
        drainer.join();
    }

    // The FIFO of input ranges determines merge precedence. Workers can
    // finish these runs in any order and return their arena charges early.
    void start_drain()
    {
        const size_t chunk_limit = std::min(data_limit, size_t{512} << 20);
        std::vector<ArenaChunk> chunks;
        size_t bytes = 0;
        for (auto *block = first_block; block; block = block->next) {
            if (chunks.empty() || block->bytes > headroom(chunk_limit, bytes)) {
                chunks.emplace_back(block);
                bytes = 0;
            }
            ++chunks.back().blocks;
            chunks.back().records += block->records;
            bytes += block->bytes;
        }
        if (!drainer.joinable()) drainer = std::thread([this] { drain_work(); });
        auto &drain = draining.emplace_back();
        drain.position = runs.size() - collected_runs;
        drain.first_run = next_run;
        drain.blocks = arena_blocks;
        next_run += chunks.size();
        drain.chunks = std::move(chunks);
        {
            std::lock_guard lock(drain_mutex);
            *queue_tail = &drain;
            queue_tail = &drain.next;
        }
        drain_ready.notify_one();
        reset_arena();
    }

    Run spill_chunk(const ArenaChunk &chunk, size_t number)
    {
        RunStage stage(trace, "spill", true, number, 1);
        std::unique_ptr<ArenaEntry[]> sorted(new ArenaEntry[chunk.records]);
        size_t index = 0;
        const ArenaBlock *block = chunk.first;
        for (size_t b = 0; b < chunk.blocks; ++b) {
            const char *record = block->data();
            for (size_t i = 0; i < block->records; ++i, ++index) {
                sorted[index] = {coordinate_key(record), index, record};
                record += record_size(record);
            }
            if (b + 1 < chunk.blocks) block = block->next;
        }
        std::sort(sorted.get(), sorted.get() + chunk.records);
        Run run{run_path(number), chunk.records};
        auto out = open_bgzf(run.path, "w1");
        for (size_t i = 0; i < chunk.records; ++i) {
            const auto &entry = sorted[i];
            run.sample(entry.key, out.get());
            write_bgzf(out.get(), entry.record, record_size(entry.record));
        }
        close_bgzf(out);
        return run;
    }

    void recover_batch(ArenaFallback reason)
    {
        log_fallback(reason);
        drop_worker_slabs();
        const bool had_drain = !draining.empty();
        collect_drains();
        if (reason == ArenaFallback::allocation || (!first_block && !had_drain))
            stop_arenas();
        if (reason == ArenaFallback::budget && first_block) {
            try {
                start_drain();
                return;
            } catch (const std::system_error &) {
                stop_arenas();
            } catch (const std::bad_alloc &) {
                stop_arenas();
            }
        }
        spill_arena();
    }

    std::string run_path(size_t number) const
    {
        return scratch + "/run-" + std::to_string(number);
    }

    std::string run_path() { return run_path(next_run++); }

    void sort_entries()
    {
        std::sort(entries.begin(), entries.end(), [](const Entry &a, const Entry &b) {
            if (a.key != b.key) return a.key < b.key;
            return a.offset < b.offset;
        });
    }

    void spill()
    {
        if (entries.empty()) return;
        RunStage stage(trace, "spill", false, next_run);
        sort_entries();
        // With arenas, a spill stalls the writer and so the next batch's SAM
        // stage. Consecutive slices of the sorted buffer are then written in
        // parallel as consecutive runs, so equal keys keep input order.
        const size_t count = entries.size();
        const size_t pieces = arenas.empty() ? 1 : std::clamp<size_t>(count / min_spill_slice, 1, spill_workers);
        const size_t first_run = next_run;
        next_run += pieces;
        std::vector<Run> made(pieces);
        parallel_jobs(pieces, pieces, [&](size_t piece) {
            const size_t begin = split_at(count, pieces, piece), end = split_at(count, pieces, piece + 1);
            Run run{run_path(first_run + piece), end - begin};
            auto out = open_bgzf(run.path, "w1");
            for (size_t i = begin; i < end; ++i) {
                run.sample(entries[i].key, out.get());
                const char *record = data.data() + entries[i].offset;
                write_bgzf(out.get(), record, record_size(record));
            }
            close_bgzf(out);
            made[piece] = std::move(run);
        }, true);
        for (auto &run : made) runs.push_back(std::move(run));
        entries.clear();
        data.clear();
    }

    void append(const char *records, size_t size)
    {
        while (size) {
            if (size < 36) throw std::runtime_error("truncated sort input BAM record");
            const size_t length = 4 + size_t(le_to_u32(reinterpret_cast<const uint8_t *>(records)));
            if (length < 36 || length > size) throw std::runtime_error("invalid sort input BAM record");
            if (length > data_limit - data.size() || entries.size() == entry_limit) spill();
            if (length > data_limit) {
                // A record larger than the chunk already belongs to the caller's buffer.
                RunStage stage(trace, "spill", false, next_run);
                Run run{run_path(), 1};
                auto out = open_bgzf(run.path, "w1");
                run.sample(coordinate_key(records), out.get());
                write_bgzf(out.get(), records, length);
                close_bgzf(out);
                runs.push_back(std::move(run));
            } else {
                entries.push_back({coordinate_key(records), data.size()});
                data.insert(data.end(), records, records + length);
            }
            records += length;
            size -= length;
        }
    }

    size_t reduce_runs(size_t disk_runs, const MergeBudget &budget, int threads, bool csi)
    {
        // Keep at least two final ranges when the resource limits permit it.
        const size_t parallel_fan_in = budget.fan_in(csi || threads == 1 ? 1 : 2);
        const size_t final_fan_in = parallel_fan_in >= 2 ? parallel_fan_in : budget.fan_in(1);
        const auto workers = budget.workers_for(2, threads);
        while (disk_runs > final_fan_in) {
            if (!workers) throw std::runtime_error("insufficient resources to merge BAM spill runs");
            const size_t fan_in = budget.fan_in(workers);
            const size_t groups = (disk_runs - 1) / fan_in + 1;
            const size_t first_run = next_run;
            next_run += groups;
            std::vector<Run> next(groups);
            const size_t active = std::min(workers, groups);
            parallel_jobs(active, groups, [&](size_t group) {
                const size_t begin = group * fan_in;
                const size_t end = begin + std::min(fan_in, disk_runs - begin);
                if (end == begin + 1) {
                    next[group] = std::move(runs[begin]);
                    return;
                }
                const size_t number = first_run + group;
                RunStage stage(trace, "merge_reduce_group", false, number, active);
                size_t records = 0;
                for (size_t i = begin; i < end; ++i) records += runs[i].count;
                Run run{run_path(number), records};
                // Each group has its own writer, so virtual offsets are
                // available without flushing a threaded compression queue.
                auto out = open_bgzf(run.path, "w1");
                merge_runs(runs, begin, end, data, entries, {}, {},
                           [&](const MergeKey &key, const char *record, size_t length) {
                    run.sample(std::get<0>(key), out.get());
                    write_bgzf(out.get(), record, length);
                });
                close_bgzf(out);
                for (size_t i = begin; i < end; ++i)
                    if (std::remove(runs[i].path.c_str()) != 0)
                        throw std::runtime_error("could not remove sort run");
                next[group] = std::move(run);
            });
            for (size_t i = disk_runs; i < runs.size(); ++i)
                next.push_back(std::move(runs[i]));
            runs = std::move(next);
            disk_runs = groups;
        }
        return disk_runs;
    }

    const std::string scratch;
    const size_t data_limit, entry_limit;
    RunTrace *const trace;
    size_t arena_limit;
    bool auto_budget;
    size_t aligner_reserve = 0;
    bool full_drains_only = false;
    size_t slab_limit = SIZE_MAX;
    std::atomic<size_t> slabs_used{0};
    const size_t page_size = std::max(1L, sysconf(_SC_PAGESIZE));
    size_t slab_size = min_slab_size;
    // Declared before the arenas and drains whose slabs it may hold.
    SlabPool slab_pool;
    std::vector<WorkerArena> arenas;
    const int spill_workers;
    std::atomic<size_t> arena_used{0};
    std::atomic<ArenaFallback> fallback{ArenaFallback::none};
    ArenaBlock *first_block = nullptr;
    ArenaBlock **tail = &first_block;
    size_t arena_blocks = 0, arena_records = 0;
    size_t next_run = 0;
    bool in_header = true;
    std::string header;
    std::vector<char> data;
    std::vector<Entry> entries;
    std::vector<Run> runs;
    std::list<ArenaDrain> draining;
    size_t collected_runs = 0;
    std::mutex drain_mutex;
    std::condition_variable drain_ready;
    ArenaDrain *queued = nullptr, **queue_tail = &queued;
    bool stopping = false;
    std::thread drainer;
    std::exception_ptr error;
};

BamSorter::BamSorter(std::string scratch, size_t memory, RunTrace *trace,
                     std::optional<size_t> arena_memory, int workers)
    : state(std::make_unique<State>(std::move(scratch), memory, trace, arena_memory, workers))
{}

BamSorter::~BamSorter() = default;

void BamSorter::write(const void *data, size_t size)
{
    // The alignment writer is a pthread entry point. Report spill failures to
    // the run driver after it joins and tears down the alignment pipeline.
    if (state->error) return;
    try {
        const auto *bytes = static_cast<const char *>(data);
        if (state->in_header) state->header.append(bytes, size);
        else state->append(bytes, size);
    } catch (...) {
        state->error = std::current_exception();
    }
}

void BamSorter::header_complete()
{
    state->in_header = false;
}

bool BamSorter::collects_blocks() const
{
    return !state->arenas.empty();
}

void BamSorter::set_aligner_reserve(size_t bytes)
{
    state->aligner_reserve = bytes;
}

void BamSorter::begin_batch()
{
    state->begin_batch();
}

void BamSorter::set_full_drains_only()
{
    state->full_drains_only = true;
}

size_t BamSorter::key_charge() const
{
    return headroom(state->arena_used.load(std::memory_order_relaxed),
                    state->slabs_used.load(std::memory_order_relaxed));
}

char *BamSorter::append_block(int worker, char *data, size_t size, size_t records)
{
    return state->append_block(worker, data, size, records);
}

bool BamSorter::commit_block(bseq1_t &first)
{
    char *slot = first.sam;
    if (!slot) return true;
    size_t bytes;
    memcpy(&bytes, slot, sizeof(bytes));
    // An encode buffer, or a fallback raised in this batch, needs finish_batch
    // after the batch's last SAM block. finish_batch clears the flag once it
    // has recovered, so a later batch starts on the arena path again.
    if (bytes || state->fallback.load(std::memory_order_relaxed) != ArenaFallback::none) return false;
    try {
        // As in finish_batch: seal records buffered before this arena, so the
        // arena follows every earlier run in input order.
        if (!state->entries.empty()) state->spill();
    } catch (const std::exception &error) {
        bam_fatal("sort arena could not write a spill run: %s", error.what());
    }
    state->retain_block(reinterpret_cast<ArenaBlock *>(slot));
    first.sam = nullptr;
    return true;
}

void BamSorter::finish_batch(bseq1_t *reads, size_t count, size_t stride)
{
    const auto reason = state->fallback.load(std::memory_order_relaxed);
    try {
        const bool spilling = reason != ArenaFallback::none;
        RunStage stage(spilling ? state->trace : nullptr, "arena_fallback", false, state->arena_blocks);
        if (spilling) state->recover_batch(reason);
        else if (!state->entries.empty()) state->spill(); // Seal records preceding this arena.
        // The worker queue can complete blocks out of order. Commit their
        // slots in read order, including accepted blocks beyond a rejection.
        for (size_t i = 0; i < count; i += stride) {
            char *slot = std::exchange(reads[i].sam, nullptr);
            if (!slot) continue;
            size_t bytes;
            memcpy(&bytes, slot, sizeof(bytes));
            if (bytes) {
                std::unique_ptr<char, decltype(&free)> encoded(slot, free);
                state->append(slot + sizeof(bytes), bytes);
            } else {
                auto *block = reinterpret_cast<ArenaBlock *>(slot);
                if (spilling) {
                    state->append(block->data(), block->bytes);
                    release_block(block);
                } else {
                    state->retain_block(block);
                }
            }
        }
        if (spilling) state->fallback.store(ArenaFallback::none, std::memory_order_relaxed);
    } catch (const std::exception &error) {
        bam_fatal("sort arena fallback could not write spill runs: %s", error.what());
    }
}

namespace {

void merge_csi(const std::vector<Run> &runs, samFile *out, sam_hdr_t *header)
{
    using Record = std::unique_ptr<bam1_t, decltype(&bam_destroy1)>;
    struct CsiCursor {
        Bgzf file;
        Record record{bam_init1(), bam_destroy1};
        uint64_t key = 0;

        bool next()
        {
            const int status = bam_read1(file.get(), record.get());
            if (status < -1) throw std::runtime_error("could not read sort run");
            if (status == -1) return false;
            const auto &core = record->core;
            key = coordinate_key(core.tid, core.pos, bam_is_rev(record.get()));
            return true;
        }
    };

    std::vector<CsiCursor> cursors;
    cursors.reserve(runs.size());
    const auto later = [&](size_t a, size_t b) {
        return std::tie(cursors[a].key, a) > std::tie(cursors[b].key, b);
    };
    std::priority_queue<size_t, std::vector<size_t>, decltype(later)> pending(later);
    for (size_t i = 0; i < runs.size(); ++i) {
        auto &cursor = cursors.emplace_back(CsiCursor{open_bgzf(runs[i].path, "r")});
        if (!cursor.record) throw std::bad_alloc();
        if (cursor.next()) pending.push(i);
    }
    while (!pending.empty()) {
        const size_t i = pending.top();
        pending.pop();
        auto &cursor = cursors[i];
        if (sam_write1(out, header, cursor.record.get()) < 0)
            throw std::runtime_error("could not write sorted BAM record");
        if (cursor.next()) pending.push(i);
    }
}

struct RangeOutput {
    explicit RangeOutput(size_t refs) : index(refs) {}

    BamBai index;
    uint64_t bytes = 0, records = 0;
    MergeKey first{}, last{};
};

struct FileCloser {
    void operator()(FILE *file) const { fclose(file); }
};
using File = std::unique_ptr<FILE, FileCloser>;

File open_file(const std::string &path, const char *mode)
{
    File file(fopen(path.c_str(), mode));
    if (!file) throw std::runtime_error("could not open BAM merge file " + path);
    return file;
}

std::unique_ptr<ArenaEntry[]> sort_arena(const std::vector<const ArenaBlock *> &blocks,
                                        size_t threads, size_t count)
{
    if (!count) return {};

    // The prefix gives each encoded record its serial input ordinal. Group
    // blocks in input order for sequential reads of the unsorted keys.
    const size_t groups = std::min(threads * 4, blocks.size());
    std::unique_ptr<ArenaEntry[]> entries(new ArenaEntry[count]);
    parallel_jobs(threads, groups, [&](size_t group) {
        const size_t last = split_at(blocks.size(), groups, group + 1);
        for (size_t b = split_at(blocks.size(), groups, group); b < last; ++b) {
            const auto &block = *blocks[b];
            const char *record = block.data();
            for (size_t i = block.ordinal; i < block.ordinal + block.records; ++i) {
                entries[i] = {coordinate_key(record), i, record};
                record += record_size(record);
            }
        }
    });

    // Sample the full key so a busy locus or the unplaced suffix can also
    // split across sort buckets. Compression later uses exact record counts.
    const size_t buckets = std::min({size_t{64}, threads * 4, count});
    const size_t samples = std::min(count, size_t{16384});
    std::vector<ArenaEntry> sample;
    sample.reserve(samples);
    for (size_t i = 0; i < samples; ++i) {
        const size_t first = split_at(count, samples, i);
        const size_t past = split_at(count, samples, i + 1);
        sample.push_back(entries[first + (i * 2654435761ULL) % (past - first)]);
    }
    std::sort(sample.begin(), sample.end());
    std::vector<ArenaEntry> cuts;
    for (size_t i = 1; i < buckets; ++i) cuts.push_back(sample[split_at(samples, buckets, i)]);
    std::vector<size_t> offsets(groups * buckets);
    std::unique_ptr<uint8_t[]> bucket_of(new uint8_t[count]);
    parallel_jobs(threads, groups, [&](size_t group) {
        const size_t last = split_at(count, groups, group + 1);
        auto *histogram = offsets.data() + group * buckets;
        for (size_t i = split_at(count, groups, group); i < last; ++i) {
            const size_t bucket = std::lower_bound(cuts.begin(), cuts.end(), entries[i]) - cuts.begin();
            bucket_of[i] = bucket;
            ++histogram[bucket];
        }
    });

    std::vector<size_t> boundaries(buckets + 1);
    size_t next = 0;
    for (size_t bucket = 0; bucket < buckets; ++bucket) {
        boundaries[bucket] = next;
        for (size_t group = 0; group < groups; ++group) {
            auto &offset = offsets[group * buckets + bucket];
            const size_t length = offset;
            offset = next;
            next += length;
        }
    }
    boundaries.back() = next;
    std::unique_ptr<ArenaEntry[]> sorted(new ArenaEntry[count]);
    parallel_jobs(threads, groups, [&](size_t group) {
        const size_t last = split_at(count, groups, group + 1);
        auto *positions = offsets.data() + group * buckets;
        for (size_t i = split_at(count, groups, group); i < last; ++i)
            sorted[positions[bucket_of[i]]++] = entries[i];
    });
    entries.reset();
    bucket_of.reset();
    parallel_jobs(threads, buckets, [&](size_t bucket) {
        std::sort(sorted.get() + boundaries[bucket], sorted.get() + boundaries[bucket + 1]);
    });
    return sorted;
}

void write_at(int fd, const char *data, size_t size, uint64_t offset)
{
    while (size) {
        const auto written = pwrite(fd, data, std::min(size, size_t{1} << 30), offset);
        if (written < 0 && errno == EINTR) continue;
        if (written <= 0) throw std::runtime_error("could not write BAM range at final offset");
        data += written;
        size -= written;
        offset += written;
    }
}

class RangeOffsets {
public:
    explicit RangeOffsets(uint64_t header_bytes) : end(header_bytes) {}

    uint64_t assign(size_t part, uint64_t bytes)
    {
        std::unique_lock<std::mutex> lock(mutex);
        ready.wait(lock, [&] { return error || part == next; });
        if (error) std::rethrow_exception(error);
        if (bytes >= (1ULL << 48) - end) throw std::runtime_error("BAM exceeds BGZF offset range");
        const uint64_t base = end;
        end += bytes;
        ++next;
        lock.unlock();
        ready.notify_all();
        return base;
    }

    void cancel()
    {
        {
            std::lock_guard<std::mutex> lock(mutex);
            if (!error) error = std::current_exception();
        }
        ready.notify_all();
    }

    uint64_t end;

private:
    std::mutex mutex;
    std::condition_variable ready;
    size_t next = 0;
    std::exception_ptr error;
};

void write_arena(const std::string &bam, const std::string &index, sam_hdr_t *header,
                 const ArenaEntry *entries, size_t count, int level, size_t threads, RunTrace *trace)
{
    const size_t refs = sam_hdr_nref(header);
    const size_t parts = std::min(count, 16 * threads);
    // Large dictionaries get one index pass over the same BGZF output.
    const bool index_ranges = BamBai::fits_range_budget(refs, parts);
    std::vector<std::optional<BamBai>> indexes(index_ranges ? parts : 0);
    std::vector<uint64_t> bases(index_ranges ? parts : 0);
    RunStage merge(trace, "merge", false, parts, threads);
    const std::string mode = "w" + std::to_string(level);
    auto prefix = open_bgzf(bam, mode.c_str());
    if (bam_hdr_write(prefix.get(), header) != 0 || bgzf_flush(prefix.get()) != 0)
        throw std::runtime_error("could not write sorted BAM header");
    const uint64_t header_bytes = bgzf_tell(prefix.get()) >> 16;
    close_bgzf(prefix);
    auto file = open_file(bam, "r+b");
    std::array<char, 28> eof;
    if (fseeko(file.get(), header_bytes, SEEK_SET) != 0 ||
        fread(eof.data(), 1, eof.size(), file.get()) != eof.size())
        throw std::runtime_error("could not locate BAM EOF block");
    const int fd = fileno(file.get());
    RangeOffsets offsets(header_bytes);
    parallel_jobs(threads, parts, [&](size_t part) {
        try {
            RunStage stage(trace, "merge_range", false, part);
            std::vector<char> compressed;
            const size_t first = split_at(count, parts, part);
            const size_t past = split_at(count, parts, part + 1);
            BgzfRangeWriter writer(compressed, level);
            if (index_ranges) {
                auto &bai = indexes[part].emplace(refs);
                for (size_t i = first; i < past; ++i) {
                    const char *record = entries[i].record;
                    const size_t length = record_size(record);
                    const auto span = record_span(record, length);
                    const uint64_t pos = writer.virtual_offset();
                    writer.write(record, length);
                    bai.add(span.tid, span.pos, span.end, span.mapped, pos, writer.virtual_offset());
                }
            } else {
                for (size_t i = first; i < past; ++i) {
                    const char *record = entries[i].record;
                    writer.write(record, record_size(record));
                }
            }
            const uint64_t last = writer.virtual_offset();
            const uint64_t bytes = writer.finish();
            if (index_ranges) indexes[part]->finish_range(last, bytes << 16);
            // Only the size prefix is ordered. Each worker owns its write,
            // and outstanding compressed buffers are bounded by worker count.
            const uint64_t base = offsets.assign(part, bytes);
            if (index_ranges) bases[part] = base;
            write_at(fd, compressed.data(), compressed.size(), base);
        } catch (...) {
            offsets.cancel();
            throw;
        }
    });
    write_at(fd, eof.data(), eof.size(), offsets.end);
    if (fclose(file.release()) != 0) throw std::runtime_error("could not close sorted BAM");
    merge.finish();

    RunStage save(trace, "index_save", false, 0);
    if (!index_ranges) {
        if (sam_index_build3(bam.c_str(), index.c_str(), 0, 1) != 0)
            throw std::runtime_error("could not build sorted BAM BAI; use --csi for records outside BAI range");
        return;
    }
    BamBai bai(refs);
    for (size_t part = 0; part < parts; ++part) bai.append(*indexes[part], bases[part]);
    bai.save(index);
}

void copy_range(int out, const std::string &path, uint64_t base, uint64_t bytes)
{
    auto in = open_file(path, "rb");
    off_t input_offset = 0;
    off_t output_offset = base;
    while (uint64_t(input_offset) < bytes) {
        const size_t count = std::min<uint64_t>(1 << 30, bytes - input_offset);
        const ssize_t copied = sys_compat::copy_file_range(fileno(in.get()), &input_offset, out, &output_offset, count, 0);
        if (copied > 0) continue;
        if (copied < 0 && errno == EINTR) continue;
        if (copied < 0 && (errno == EINVAL || errno == ENOSYS || errno == EOPNOTSUPP ||
                           errno == EXDEV || errno == EPERM)) break;
        throw std::runtime_error("could not copy BAM range");
    }
    if (uint64_t(input_offset) < bytes) {
        if (fseeko(in.get(), input_offset, SEEK_SET) != 0)
            throw std::runtime_error("could not seek to BAM range input");
        std::vector<char> buffer(1 << 20);
        for (uint64_t copied = input_offset; copied < bytes;) {
            const size_t count = std::min<uint64_t>(buffer.size(), bytes - copied);
            if (fread(buffer.data(), 1, count, in.get()) != count)
                throw std::runtime_error("could not read BAM range");
            write_at(out, buffer.data(), count, base + copied);
            copied += count;
        }
    }
    if (std::remove(path.c_str()) != 0) throw std::runtime_error("could not remove BAM range");
}

} // namespace

void BamSorter::finish(const std::string &bam, const std::string &index, int level, int threads, bool csi)
{
    if (state->error) std::rethrow_exception(state->error);
    state->stop_drainer();
    state->collect_drains();
    // Slabs released from here on, including by an allocation recovery of the
    // last arena, are unmapped before the merge budget is measured.
    state->slab_pool.set_size(0);
    state->evict_slabs();
    std::unique_ptr<ArenaEntry[]> sorted;
    if (collects_blocks() && (state->arena_records || (state->runs.empty() && state->entries.empty()))) {
        try {
            const size_t count = state->arena_records;
            RunStage sort(state->trace, "sort_arena", false, 0, threads);
            sorted = sort_arena(state->ordered_blocks(), threads, count);
            sort.finish();
            if (state->runs.empty()) {
                auto header = sorted_header(state->header);
                write_arena(bam, index, header.get(), sorted.get(), count, level, threads, state->trace);
                if (state->trace && state->trace->enabled)
                    fprintf(stderr, "[run] sort arena reserved_bytes=%zu budget=%zu\n",
                            state->arena_used.load(std::memory_order_relaxed), state->arena_limit);
                fprintf(stderr, "[run] sorted 0 spill runs; %zu arena records\n", count);
                return;
            }
            Run memory{{}, count};
            memory.arena = sorted.get();
            for (size_t i = 0; i < count; ++i) memory.sample(sorted[i].key, nullptr);
            state->runs.push_back(std::move(memory));
        } catch (const std::bad_alloc &) {
            sorted.reset();
            state->log_fallback(ArenaFallback::allocation);
            state->drop_worker_slabs();
            state->spill_arena();
        }
    }
    if (csi) {
        state->spill();
        std::vector<char>().swap(state->data);
        std::vector<Entry>().swap(state->entries);
    }
    const size_t spilled = state->runs.size() - (sorted != nullptr);
    if (!state->entries.empty()) {
        RunStage stage(state->trace, "sort_in_memory", false, state->entries.size());
        state->sort_entries();
        Run memory{{}, state->entries.size()};
        for (const Entry &entry : state->entries) memory.sample(entry.key, nullptr);
        state->runs.push_back(std::move(memory));
    }
    const auto budget = merge_budget(spilled, threads);
#if defined(__GLIBC__)
    // Under an address-space limit, keep glibc's mmap threshold at its default. Otherwise it rises to the
    // size of the first large buffer freed (HTSlib allocates each run's file buffer at the file system's block
    // size, 1 MiB on NFS, before it is capped), and later buffers come from a heap that freed buffers leave
    // fragmented. jemalloc builds do not use this allocator.
    if (budget.address_space != SIZE_MAX) mallopt(M_MMAP_THRESHOLD, 128 << 10);
#endif
    const size_t disk_runs = state->reduce_runs(spilled, budget, threads, csi);

    auto header = sorted_header(state->header);
    const auto &runs = state->runs;
    const auto &data = state->data;
    const auto &entries = state->entries;
    if (csi) {
        // Keep HTSlib's CSI geometry and index writer for large references.
        RunStage merge(state->trace, "merge", false, runs.size(), threads);
        const std::string mode = "wb" + std::to_string(level);
        BamFile out(sam_open(bam.c_str(), mode.c_str()), hts_close);
        if (!out) throw std::runtime_error("could not open sorted BAM");
        if (threads > 1 && hts_set_threads(out.get(), threads) != 0)
            throw std::runtime_error("could not start sorted BAM compression workers");
        if (sam_hdr_write(out.get(), header.get()) != 0 ||
            sam_idx_init(out.get(), header.get(), 14, index.c_str()) != 0)
            throw std::runtime_error("could not initialize sorted BAM index");
        merge_csi(runs, out.get(), header.get());
        {
            RunStage stage(state->trace, "index_save", false, 0);
            if (sam_idx_save(out.get()) != 0) throw std::runtime_error("could not write sorted BAM index");
        }
        if (hts_close(out.release()) != 0) throw std::runtime_error("could not close sorted BAM");
    } else {
        const size_t refs = sam_hdr_nref(header.get());
        const size_t workers = runs.empty() ? 1 : std::max<size_t>(1, budget.workers_for(disk_runs, threads));
        // Many short ranges balance the workers. The ranges reach the output
        // through one ordered writer, which joins each into the BAM while
        // later ranges are still merging.
        size_t partitions = workers > 1 ? workers * merge_ranges_per_worker : 1;
        while (partitions > workers && !BamBai::fits_range_budget(refs, partitions)) partitions /= 2;
        partitions = std::max(partitions, workers);
        RunStage merge(state->trace, "merge", false, runs.size(), partitions);
        const auto cuts = plan_ranges(runs, partitions);
        const std::string mode = "w" + std::to_string(level);
        const auto range_path = [&](size_t part) {
            return part == 0 ? bam : state->scratch + "/range-" + std::to_string(part);
        };
        const auto merge_range = [&](size_t part) {
            RunStage stage(state->trace, "merge_range", false, part);
            auto range = std::make_unique<RangeOutput>(refs);
            const auto path = range_path(part);
            uint64_t header_bytes = 0;
            if (part == 0) {
                auto prefix = open_bgzf(path, mode.c_str());
                if (bam_hdr_write(prefix.get(), header.get()) != 0 || bgzf_flush(prefix.get()) != 0)
                    throw std::runtime_error("could not write sorted BAM header");
                header_bytes = bgzf_tell(prefix.get()) >> 16;
                close_bgzf(prefix);
            }
            auto file = open_file(path, part == 0 ? "r+b" : "wb");
            if (fseeko(file.get(), header_bytes, SEEK_SET) != 0)
                throw std::runtime_error("could not seek to BAM range output");
            BgzfRangeWriter out(file.get(), level, header_bytes);
            merge_runs(runs, 0, runs.size(), data, entries, cuts[part], cuts[part + 1],
                       [&](const MergeKey &key, const char *record, size_t length) {
                const auto span = record_span(record, length);
                const uint64_t first = out.virtual_offset();
                out.write(record, length);
                range->index.add(span.tid, span.pos, span.end, span.mapped, first, out.virtual_offset());
                if (range->records++ == 0) range->first = key;
                range->last = key;
            });
            const uint64_t previous_end = out.virtual_offset();
            range->bytes = out.finish();
            range->index.finish_range(previous_end, range->bytes << 16);
            if (fclose(file.release()) != 0) throw std::runtime_error("could not close BAM range");
            return range;
        };

        // Workers take ranges in BAM order. This thread appends each finished
        // range at its offset, in order, so a single writer holds the file.
        std::vector<std::unique_ptr<RangeOutput>> ranges(partitions);
        std::mutex range_mutex;
        std::condition_variable range_done;
        std::atomic<size_t> next_range{0};
        bool failed = false;
        const auto work = [&] {
            try {
                for (size_t part; (part = next_range.fetch_add(1, std::memory_order_relaxed)) < partitions; ) {
                    auto range = merge_range(part);
                    std::lock_guard lock(range_mutex);
                    ranges[part] = std::move(range);
                    range_done.notify_all();
                }
            } catch (...) {
                next_range.store(partitions, std::memory_order_relaxed);
                {
                    std::lock_guard lock(range_mutex);
                    failed = true;
                }
                range_done.notify_all();
                throw;
            }
        };
        std::vector<std::future<void>> pending;
        BamBai combined(refs);
        size_t empty = 0, split_ties = 0, within_run = 0;
        try {
            pending.reserve(workers);
            for (size_t i = 0; i < workers; ++i) pending.push_back(std::async(std::launch::async, work));
            File out(nullptr);
            std::array<char, 28> eof;
            uint64_t base = 0;
            Cut last;
            for (size_t part = 0; part < partitions; ++part) {
                std::unique_ptr<RangeOutput> range;
                {
                    std::unique_lock lock(range_mutex);
                    range_done.wait(lock, [&] { return failed || ranges[part]; });
                    if (!ranges[part]) break;
                    range = std::move(ranges[part]);
                }
                if (part == 0 && partitions > 1) {
                    // Each worker closes a complete BGZF stream. Save the first
                    // stream's 28-byte EOF block and retain a single EOF at the end.
                    out = open_file(bam, "r+b");
                    if (fseeko(out.get(), range->bytes, SEEK_SET) != 0 ||
                        fread(eof.data(), 1, eof.size(), out.get()) != eof.size())
                        throw std::runtime_error("could not locate BAM EOF block");
                } else if (part > 0) {
                    RunStage stage(state->trace, "merge_copy", false, part);
                    copy_range(fileno(out.get()), range_path(part), base, range->bytes);
                }
                if (range->records == 0) ++empty;
                else {
                    if (last && std::get<0>(*last) == std::get<0>(range->first)) {
                        ++split_ties;
                        if (std::get<1>(*last) == std::get<1>(range->first)) ++within_run;
                    }
                    last = range->last;
                }
                combined.append(range->index, base);
                base += range->bytes;
                if (base >= (1ULL << 48)) throw std::runtime_error("BAM exceeds BGZF offset range");
            }
            for (auto &worker : pending) worker.get();
            if (out) {
                const int fd = fileno(out.get());
                write_at(fd, eof.data(), eof.size(), base);
                if (ftruncate(fd, base + eof.size()) != 0) throw std::runtime_error("could not size sorted BAM");
                if (fclose(out.release()) != 0) throw std::runtime_error("could not close sorted BAM");
            }
        } catch (...) {
            next_range.store(partitions, std::memory_order_relaxed);
            for (auto &worker : pending)
                if (worker.valid()) worker.wait();
            throw;
        }
        merge.finish();

        RunStage stage(state->trace, "index_save", false, 0);
        combined.save(index);
        if (state->trace && state->trace->enabled)
            fprintf(stderr, "[run] merge ranges=%zu workers=%zu empty=%zu split_ties=%zu within_run=%zu\n",
                    partitions, workers, empty, split_ties, within_run);
    }
    fprintf(stderr, "[run] sorted %zu spill runs\n", spilled);
}
