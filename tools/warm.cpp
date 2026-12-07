// nubwa-warm [--check | --populate] [--threads N] FILE...: move the cached parts of read-only index files to 2 MiB
// page-cache folios.
//
// A file first read through a mapping advised with MADV_HUGEPAGE is cached in 2 MiB folios, and every
// aligner that maps it then gets huge mappings. A file first read with read() (cp, dd, an unadvised
// mapping) stays in small folios until it leaves the page cache; this kernel cannot collapse file folios
// in place (MADV_COLLAPSE needs CONFIG_READ_ONLY_THP_FOR_FS). For each 2 MiB-aligned chunk of FILE that is
// cached and verified not to be in a 2 MiB folio, the tool drops that chunk from the page cache with
// POSIX_FADV_DONTNEED and reads it again through an advised mapping. Pages that another process has
// mapped stay where they are, so running aligners are not disturbed (and those chunks stay small).
// A chunk whose folio size cannot be determined (no PAGEMAP_SCAN, a failed fault) is never dropped.
// --populate also reads the chunks that are not cached; --check only reports. FILE must be a regular,
// read-only file owned by this user; others are refused.
#include "index_memory.h"

#include <cinttypes>
#include <sys/stat.h>
#include <string>
#include <vector>

namespace {

enum State : uint8_t { absent, small, huge, unknown };

struct Counts {
    size_t chunks = 0, cached = 0, huge = 0, unknown = 0;
};

// Reads [from, from + length) of fd with pread, so that it is cached even if the mapping cannot fault it in.
bool read_range(int fd, uint64_t from, size_t length)
{
    std::vector<char> buffer(std::min<size_t>(length, index_huge_bytes));
    while (length) {
        const ssize_t n = pread(fd, buffer.data(), std::min(length, buffer.size()), off_t(from));
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) return false;
        from += uint64_t(n);
        length -= size_t(n);
    }
    return true;
}

// Faults chunk c in through the advised mapping (or, failing that, reads it) and classifies it: huge only
// if the pagemap shows a PMD mapping of the whole chunk, small if it shows none, unknown otherwise.
// Test hooks (test/warm_test.sh): NUBWA_WARM_TEST_NO_POPULATE=1 makes every MADV_POPULATE_READ fail, and
// NUBWA_WARM_TEST_NO_PAGEMAP=1 makes the folio size unknown, as on a kernel without PAGEMAP_SCAN.
bool test_hook(const char *name)
{
    const char *value = std::getenv(name);
    return value && !std::strcmp(value, "1");
}

State load_chunk(int fd, const index_shared::Map &map, size_t size, size_t c)
{
    static const bool no_populate = test_hook("NUBWA_WARM_TEST_NO_POPULATE");
    static const bool no_pagemap = test_hook("NUBWA_WARM_TEST_NO_PAGEMAP");
    const size_t chunk = index_huge_bytes, from = c * chunk, length = std::min(chunk, size - from);
    auto *at = static_cast<char *>(map.base) + from;
    bool faulted = false;
#ifdef MADV_POPULATE_READ
    faulted = !no_populate && madvise(at, length, MADV_POPULATE_READ) == 0;
#endif
    if (!faulted) {
        read_range(fd, from, length);
        return unknown;   // read, but not through the mapping: folio size not verified
    }
    const size_t h = no_pagemap ? SIZE_MAX : index_thp::huge_bytes(at, length);
    if (h == SIZE_MAX) return unknown;
    return length == chunk && h >= chunk ? huge : small;
}

// Per chunk: absent (no page resident), or the state of a cached chunk after faulting it in here. With
// populate_all, absent chunks are read too. Returns false if the file cannot be mapped or surveyed.
bool survey(int fd, size_t size, bool populate_all, int threads, std::vector<uint8_t> &state)
{
    const size_t chunk = index_huge_bytes, chunks = (size + chunk - 1) / chunk;
    const auto map = index_shared::map(fd, 0, size, true);
    if (!map.data) return false;
    const size_t page = size_t(sysconf(_SC_PAGESIZE));
    std::vector<unsigned char> resident((size + page - 1) / page);
    if (mincore(map.base, size, resident.data())) {
        munmap(map.base, map.length);
        return false;
    }
    state.assign(chunks, absent);
    std::vector<uint8_t> cached(chunks, 0);
    for (size_t p = 0; p < resident.size(); ++p)
        if (resident[p] & 1) cached[p * page / chunk] = 1;
    std::atomic<size_t> next{0};
    auto work = [&] {
        index_shared::Interleave interleave;
        for (size_t c; (c = next.fetch_add(1)) < chunks;)
            if (cached[c] || populate_all) state[c] = load_chunk(fd, map, size, c);
    };
    std::vector<std::thread> pool;
    try {
        for (int i = 1; i < threads; ++i) pool.emplace_back(work);
    } catch (const std::system_error &) {
        // Fewer workers only reduce parallelism.
    }
    work();
    for (auto &thread : pool) thread.join();
    munmap(map.base, map.length);
    return true;
}

Counts count(const std::vector<uint8_t> &state)
{
    Counts c;
    c.chunks = state.size();
    for (uint8_t s : state) {
        c.cached += s != absent;
        c.huge += s == huge;
        c.unknown += s == unknown;
    }
    return c;
}

} // namespace

int main(int argc, char **argv)
{
    bool populate_all = false, check = false;
    int threads = 8, first = 1;
    for (; first < argc && argv[first][0] == '-'; ++first) {
        if (!std::strcmp(argv[first], "--populate")) populate_all = true;
        else if (!std::strcmp(argv[first], "--check")) check = true;
        else if (!std::strcmp(argv[first], "--threads") && first + 1 < argc) threads = std::atoi(argv[++first]);
        else break;
    }
    if (first >= argc || threads < 1 || threads > 64 || (check && populate_all)) {
        std::fprintf(stderr, "Usage: nubwa-warm [--check | --populate] [--threads N] FILE...\n");
        return 2;
    }
    int status = 0;
    for (int i = first; i < argc; ++i) {
        const auto started = std::chrono::steady_clock::now();
        const char *path = argv[i];
        const int fd = open(path, O_RDONLY | O_CLOEXEC | O_NONBLOCK);
        struct stat st{};
        if (fd < 0 || fstat(fd, &st) || !S_ISREG(st.st_mode) || st.st_size <= 0) {
            std::fprintf(stderr, "nubwa-warm: %s is not a nonempty regular file\n", path);
            if (fd >= 0) close(fd);
            status = 1;
            continue;
        }
        // Only this user's published (read-only) files: dropping page cache affects everyone who reads them.
        if (st.st_uid != geteuid() || (st.st_mode & 0222)) {
            std::fprintf(stderr, "nubwa-warm: refusing %s: not a read-only file owned by this user\n", path);
            close(fd);
            status = 1;
            continue;
        }
        const size_t size = size_t(st.st_size), chunk = index_huge_bytes;
        std::vector<uint8_t> state;
        if (!survey(fd, size, populate_all, threads, state)) {
            std::fprintf(stderr, "nubwa-warm: cannot map or survey %s\n", path);
            close(fd);
            status = 1;
            continue;
        }
        const Counts before = count(state);
        // Drop the chunks verified small (whole 2 MiB chunks only; a short tail chunk is left alone).
        std::vector<uint8_t> dropped(state.size(), 0);
        size_t drops = 0;
        for (size_t c = 0; !check && c < state.size(); ++c) {
            if (state[c] != small || (c + 1) * chunk > size) continue;
            size_t end = c + 1;
            while (end < state.size() && state[end] == small && (end + 1) * chunk <= size) ++end;
            if (!posix_fadvise(fd, off_t(c * chunk), off_t((end - c) * chunk), POSIX_FADV_DONTNEED)) {
                std::fill(dropped.begin() + c, dropped.begin() + end, 1);
                drops += end - c;
            }
            c = end - 1;
        }
        // Read the dropped chunks again through an advised mapping (or with pread if it cannot be mapped).
        if (drops) {
            const auto map = index_shared::map(fd, 0, size, true);
            std::atomic<size_t> next{0};
            auto work = [&] {
                index_shared::Interleave interleave;
                for (size_t c; (c = next.fetch_add(1)) < dropped.size();) {
                    if (!dropped[c]) continue;
                    if (map.data) load_chunk(fd, map, size, c);
                    else read_range(fd, c * chunk, std::min(chunk, size - c * chunk));
                }
            };
            std::vector<std::thread> pool;
            try {
                for (int t = 1; t < threads; ++t) pool.emplace_back(work);
            } catch (const std::system_error &) {
            }
            work();
            for (auto &thread : pool) thread.join();
            if (map.data) munmap(map.base, map.length);
        }
        // Report only what a fresh survey verifies.
        std::vector<uint8_t> verified = state;
        if (drops && !survey(fd, size, false, threads, verified)) {
            std::fprintf(stderr, "nubwa-warm: cannot survey %s after rereading it\n", path);
            status = 1;
        }
        const Counts after = count(verified);
        std::printf("%s: %" PRIu64 " bytes, 2 MiB chunks %zu; cached %zu, huge %zu, unknown %zu before; "
                    "dropped and reread %zu; cached %zu, huge %zu, unknown %zu after (%.1f%% of cached); %.1f s\n",
                    path, uint64_t(size), before.chunks, before.cached, before.huge, before.unknown, drops,
                    after.cached, after.huge, after.unknown,
                    after.cached ? 100.0 * double(after.huge) / double(after.cached) : 0.0,
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count());
        close(fd);
    }
    return status;
}
