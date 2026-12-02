#ifndef BWA_EXPANDED_REFERENCE_MAP_H
#define BWA_EXPANDED_REFERENCE_MAP_H

#include "expanded_reference.h"
#include "env_default.h"
#include <algorithm>
#include <array>
#include <fcntl.h>
#include <sys/stat.h>
#include <thread>

namespace expanded_reference {

inline bool enabled()
{
    return env_default_on("BWAOPT_REF0123_MMAP");
}

#if defined(__linux__) && defined(MADV_POPULATE_READ)
inline bool same_file(const struct stat &a, const struct stat &b)
{
    return a.st_dev == b.st_dev && a.st_ino == b.st_ino && a.st_size == b.st_size &&
        a.st_mtim.tv_sec == b.st_mtim.tv_sec && a.st_mtim.tv_nsec == b.st_mtim.tv_nsec &&
        a.st_ctim.tv_sec == b.st_ctim.tv_sec && a.st_ctim.tv_nsec == b.st_ctim.tv_nsec;
}

inline bool populate(uint8_t *mapping, size_t bytes, int nthreads)
{
    // Match the stock reader's cap and split at OS page boundaries. Check for
    // prefault errors before handing the map to workers or emitting SAM.
    const long page_size = sysconf(_SC_PAGESIZE);
    if (page_size <= 0) return false;
    const size_t page = static_cast<size_t>(page_size);
    const size_t pages = (bytes - 1) / page + 1;
    const size_t workers = std::min<size_t>(pages, std::clamp(nthreads, 1, 8));
    std::array<std::thread, 7> threads;
    std::array<bool, 8> ok{};
    const auto first_touch = [&](size_t worker) {
        index_shared::Interleave interleave;
        const size_t first_page = pages / workers * worker + std::min(worker, pages % workers);
        const size_t count = pages / workers + (worker < pages % workers);
        const size_t first = first_page * page;
        const size_t length = first_page + count == pages ? bytes - first : count * page;
        ok[worker] = madvise(mapping + first, length, MADV_POPULATE_READ) == 0;
    };
    bool launched = true;
    try {
        for (size_t thread = 1; thread < workers; ++thread)
            threads[thread - 1] = std::thread(first_touch, thread);
    } catch (...) {
        // Thread creation and allocation failures both keep the started
        // prefix alive until its members join.
        launched = false;
    }
    if (launched) first_touch(0);
    for (auto &thread : threads) if (thread.joinable()) thread.join();
    return launched && std::all_of(ok.begin(), ok.begin() + workers, [](bool complete) { return complete; });
}
#endif

// This opt-in assumes a stable, published index for the entire alignment,
// just as for the mapped text-SA. Stamps reject changes observed during the
// admission window. They cannot protect an opted-in inode against later edits.
inline const char *try_map(teardown::ExpandedReference &owner, FILE *file, const char *path,
                           int64_t length, int64_t packed_length, int64_t fm_rows, int nthreads)
{
#if defined(__linux__) && defined(MADV_POPULATE_READ)
    if (length <= 0 || packed_length <= 0 || packed_length > INT64_MAX / 2 ||
        length != 2 * packed_length || fm_rows <= 1 || length != fm_rows - 1 ||
        uint64_t(length) > SIZE_MAX)
        return "size";
    const int source = fileno(file);
    struct stat before, after, named;
    if (fstat(source, &before) || !S_ISREG(before.st_mode) || before.st_size != length)
        return "open-file";
    if (fstatat(AT_FDCWD, path, &named, 0) || !same_file(before, named))
        return "identity";
    const int fd = fcntl(source, F_DUPFD_CLOEXEC, 0);
    if (fd < 0) return "descriptor";
    const size_t bytes = size_t(length);
    void *mapping = mmap(nullptr, bytes, PROT_READ, MAP_PRIVATE, fd, 0);
    if (mapping == MAP_FAILED) {
        close(fd);
        return "mmap";
    }
    const char *failure = nullptr;
    if (!populate(static_cast<uint8_t *>(mapping), bytes, nthreads))
        failure = "populate";
    else if (fstat(fd, &after) || fstatat(AT_FDCWD, path, &named, 0) ||
             !same_file(before, after) || !same_file(before, named))
        failure = "identity";
    if (failure) {
        munmap(mapping, bytes);
        close(fd);
        return failure;
    }
    owner.adopt_mapping(mapping, bytes, fd);
    return nullptr;
#else
    (void)owner; (void)file; (void)path; (void)length; (void)packed_length; (void)fm_rows; (void)nthreads;
    return "unsupported";
#endif
}

} // namespace expanded_reference
#endif
