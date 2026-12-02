#pragma once

#include "pac_decode.h"
#include "env_default.h"
#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cstdlib>
#include <sys/stat.h>
#include <thread>
#include <unistd.h>
#include <vector>

namespace pac_aln {

inline bool requested()
{
    return env_default_on("BWAOPT_PAC_ALN_CAPACITY");
}

inline bool read_chunk(int fd, uint8_t *buffer, size_t size, int64_t offset)
{
    while (size != 0) {
        const ssize_t got = pread(fd, buffer, size, offset);
        if (got < 0 && errno == EINTR) continue;
        if (got <= 0) return false;
        offset += got;
        buffer += got;
        size -= got;
    }
    return true;
}

inline bool matches_expanded(int fd, const uint8_t *pac, int64_t bases, int64_t expanded_size, int threads)
{
    struct stat before{};
    if (!pac || bases <= 0 || bases > INT64_MAX / 2 || expanded_size != 2 * bases ||
        !available() || fstat(fd, &before) || !S_ISREG(before.st_mode) ||
        before.st_size != expanded_size) return false;

    constexpr int64_t chunk = 1 << 20;
    const int64_t strand_chunks = (bases + chunk - 1) / chunk;
    const int workers = std::max(1, std::min(8, threads));
    std::atomic<int64_t> next{0};
    std::atomic<bool> equal{true};
    auto compare = [&] {
        try {
            std::vector<uint8_t> original(chunk), decoded(chunk);
            while (equal.load(std::memory_order_relaxed)) {
                const int64_t job = next.fetch_add(1, std::memory_order_relaxed);
                if (job >= 2 * strand_chunks) return;
                const int64_t strand = job / strand_chunks;
                const int64_t lo = strand * bases + job % strand_chunks * chunk;
                const int64_t hi = lo + std::min(chunk, (strand + 1) * bases - lo);
                if (!read_chunk(fd, original.data(), hi - lo, lo) ||
                    !extract<false>(pac, bases, lo, hi, decoded.data()) ||
                    std::memcmp(original.data(), decoded.data(), hi - lo)) {
                    equal.store(false, std::memory_order_relaxed);
                    return;
                }
            }
        } catch (...) {
            equal.store(false, std::memory_order_relaxed);
        }
    };
    std::vector<std::thread> pool;
    try {
        pool.reserve(workers - 1);
        for (int worker = 1; worker < workers; ++worker) pool.emplace_back(compare);
        compare();
    } catch (...) {
        equal.store(false, std::memory_order_relaxed);
    }
    for (auto &worker : pool) worker.join();

    struct stat after{};
    return equal.load(std::memory_order_relaxed) && fstat(fd, &after) == 0 &&
           before.st_dev == after.st_dev && before.st_ino == after.st_ino && before.st_size == after.st_size &&
           before.st_mtim.tv_sec == after.st_mtim.tv_sec && before.st_mtim.tv_nsec == after.st_mtim.tv_nsec &&
           before.st_ctim.tv_sec == after.st_ctim.tv_sec && before.st_ctim.tv_nsec == after.st_ctim.tv_nsec;
}

} // namespace pac_aln
