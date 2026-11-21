// Long-lived index storage only: advise before any file data touches the pages.
#ifndef BWA_INDEX_MEMORY_H
#define BWA_INDEX_MEMORY_H
#include <sys/mman.h>
#include <unistd.h>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <atomic>
#include <thread>
#include <vector>
#include <cstdint>
#include <time.h>
#include <cstring>

enum class IndexReadRole { ordinary, checkpoints };
static constexpr uint64_t index_default_max_fault_ns = 5000000;

static inline bool index_thp_enabled(IndexReadRole role = IndexReadRole::ordinary)
{
    const char *value = std::getenv("BWAOPT_THP");
    return value && (std::strcmp(value, "1") == 0 ||
                     (role == IndexReadRole::checkpoints && std::strcmp(value, "cp") == 0));
}

static inline bool index_checkpoint_labels()
{
    static const bool enabled = [] {
        const char *value = std::getenv("BWAOPT_CP_THP_LABELS");
        return value && std::strcmp(value, "1") == 0;
    }();
    return enabled;
}

static inline size_t index_rounded_bytes(size_t bytes)
{
    constexpr size_t huge = 2UL << 20;
    return bytes ? ((bytes + huge - 1) / huge) * huge : huge;
}

static inline uint64_t index_checkpoint_label_clock()
{
    timespec now{};
    if (clock_gettime(CLOCK_MONOTONIC, &now)) return 0;
    return uint64_t(now.tv_sec) * 1000000000ULL + now.tv_nsec;
}

static inline void *index_malloc(size_t bytes)
{
    const size_t huge = 2UL << 20;
    const size_t rounded = (bytes + huge - 1) & ~(huge - 1);
    void *p = NULL;
    if (posix_memalign(&p, huge, rounded ? rounded : huge)) {
        fprintf(stderr, "Index allocation failed (%zu bytes)\n", bytes);
        exit(EXIT_FAILURE);
    }
    return p; // compatible with free() and _mm_free()
}

// Disjoint, huge-page-aligned chunks let several workers fault/read the index.
// pread leaves stdio state alone; reposition the stream once after joining.
static inline void index_read(FILE *file, void *dst, size_t bytes, int nthreads, uint64_t max_fault_ns = index_default_max_fault_ns,
                              IndexReadRole role = IndexReadRole::ordinary)
{
    const size_t huge = 2UL << 20;
    // Record advice success before first touch. Unsupported advice is optional;
    // it must neither enable the fault guard nor fail an otherwise valid read.
    const size_t rounded = ((bytes + huge - 1) / huge) * huge;
    const bool thp_requested = index_thp_enabled(role);
    const bool advised = !madvise(dst, rounded ? rounded : huge,
                                  thp_requested ? MADV_HUGEPAGE : MADV_NOHUGEPAGE);
    const int advice_error = advised ? 0 : errno;
    const bool guard = thp_requested && advised;
    int nt = std::max(1, std::min(nthreads, 8));
    off_t start = ftello(file);
    if (start < 0) { perror("Index ftello"); exit(EXIT_FAILURE); }
    size_t chunk = (((bytes + nt - 1) / nt + huge - 1) / huge) * huge;
    std::atomic<bool> failed(false), slow_fault(false);
    std::vector<uint64_t> worst_fault(nt, 0);
    std::vector<size_t> ordinary_bytes(nt, 0);
    auto read_chunk = [&](int t) {
        size_t begin = std::min(bytes, size_t(t) * chunk);
        size_t end = std::min(bytes, begin + chunk);
        // Avoid repeating synchronous THP compaction on fragmented hosts.
        // One slow fault makes all readers use ordinary pages for their own
        // untouched suffixes. Keep that advice through pread, then restore
        // huge-page eligibility after all readers join.
        uint64_t worst = 0;
        size_t suffix = end;
        for (size_t page = begin; page < end; page += huge) {
            if (slow_fault.load(std::memory_order_relaxed)) {
                suffix = page;
                break;
            }
            if (!guard) {
                ((volatile char *)dst)[page] = 0;
                continue;
            }
            timespec before, after;
            clock_gettime(CLOCK_MONOTONIC, &before);
            ((volatile char *)dst)[page] = 0;
            clock_gettime(CLOCK_MONOTONIC, &after);
            uint64_t elapsed = (after.tv_sec - before.tv_sec) * 1000000000ULL
                             + after.tv_nsec - before.tv_nsec;
            worst = std::max(worst, elapsed);
            if (elapsed > max_fault_ns) {
                slow_fault.store(true, std::memory_order_relaxed);
                suffix = std::min(end, page + huge);
                break;
            }
        }
        worst_fault[t] = worst;
        if (suffix < end) {
            size_t advised = ((end - suffix + huge - 1) / huge) * huge;
            if (madvise((char *)dst + suffix, advised, MADV_NOHUGEPAGE)) {
                perror("Index MADV_NOHUGEPAGE fallback");
            }
            ordinary_bytes[t] = end - suffix;
        }
        while (begin < end) {
            size_t len = std::min(end - begin, size_t(8UL << 20));
            ssize_t n = pread(fileno(file), (char *)dst + begin, len, start + begin);
            if (n < 0 && errno == EINTR) continue;
            if (n <= 0) { failed = true; break; }
            begin += n;
        }
    };
    std::vector<std::thread> workers;
    for (int t = 1; t < nt; ++t) workers.emplace_back(read_chunk, t);
    read_chunk(0);
    for (auto &worker : workers) worker.join();
    size_t ordinary = 0;
    uint64_t worst = 0;
    for (int t = 0; t < nt; ++t) {
        ordinary += ordinary_bytes[t];
        worst = std::max(worst, worst_fault[t]);
    }
    if (!failed && ordinary && guard) {
        size_t rounded = ((bytes + huge - 1) / huge) * huge;
        if (madvise(dst, rounded, MADV_HUGEPAGE))
            perror("Index MADV_HUGEPAGE restore");
        fprintf(stderr, "* Index THP fallback: %zu/%zu bytes; slowest fault %.3f ms (limit %.3f ms)\n",
                ordinary, bytes, worst / 1e6, max_fault_ns / 1e6);
    }
    if (failed || fseeko(file, start + bytes, SEEK_SET)) {
        fprintf(stderr, "Unable to read complete index array (%zu bytes)\n", bytes);
        exit(EXIT_FAILURE);
    }
    if (role == IndexReadRole::checkpoints && index_checkpoint_labels()) {
        std::fprintf(stderr, "[CP-THP] stage=checked_read pid=%ld base=%p bytes=%zu rounded=%zu "
                     "time_ns=%llu requested=%d advice_errno=%d guard=%d fallback_bytes=%zu worst_fault_ns=%llu\n",
                     long(getpid()), dst, bytes, index_rounded_bytes(bytes),
                     static_cast<unsigned long long>(index_checkpoint_label_clock()), thp_requested,
                     advice_error, guard, ordinary, static_cast<unsigned long long>(worst));
    }
}
#endif
