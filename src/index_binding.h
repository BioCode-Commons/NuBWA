// Binding of a sidecar to the index files it was built from.
//
// Every sidecar records, for each index file it depends on, the file's identity at build time (device, inode,
// size, modification and change times) and the file's size and CRC-32. At load:
//
// 1. If the current identity equals the recorded one, the file is accepted as before, at no cost.
// 2. Otherwise (the index was copied, or is read on another node of a network file system, which gives other
//    device and inode numbers and change times), the file's current size and CRC-32 are compared with the
//    recorded ones. The sidecar is used only if every such file matches.
//
// The CRC-32 of a file is computed in parallel with pread and checked against a re-stat of the file after the
// read. Results are kept for the rest of the process and in a small per-user cache, keyed by the full
// identity, so the content check is paid once per identity: $NUBWA_BINDING_CACHE if set, else
// ${XDG_CACHE_HOME:-$HOME/.cache}/nubwa/bindings; NUBWA_BINDING_CACHE=0 disables it. Only entries that are
// regular files owned by this user and not writable by group or others, in a directory owned by this user
// and not writable by group or others, are read. A failure of the cache only costs a recomputation.
#ifndef NUBWA_INDEX_BINDING_H
#define NUBWA_INDEX_BINDING_H

#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <cinttypes>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dlfcn.h>
#include <fcntl.h>
#include <mutex>
#include <set>
#include <string>
#include <sys/stat.h>
#include <thread>
#include <type_traits>
#include <unistd.h>
#include <utility>
#include <vector>
#include <zlib.h>

namespace index_binding {

// dev, ino, size, mtime sec, mtime nsec, ctime sec, ctime nsec: the layout of every sidecar's identity.
using Stamp = std::array<uint64_t, 7>;

struct Content {
    uint64_t bytes = 0;
    uint32_t crc = 0;
};

constexpr unsigned max_threads = 16;
constexpr size_t chunk_bytes = size_t(8) << 20;

inline Stamp stamp(const struct stat &s)
{
    return {uint64_t(s.st_dev), uint64_t(s.st_ino), uint64_t(s.st_size),
            uint64_t(s.st_mtim.tv_sec), uint64_t(s.st_mtim.tv_nsec),
            uint64_t(s.st_ctim.tv_sec), uint64_t(s.st_ctim.tv_nsec)};
}

inline bool stamp_fd(int fd, Stamp &out)
{
    struct stat s{};
    if (fstat(fd, &s) || !S_ISREG(s.st_mode) || s.st_size < 0) return false;
    out = stamp(s);
    return true;
}

// CRC-32 (zlib convention); libdeflate's carry-less multiply version when the host has it.
inline uint32_t crc32_update(uint32_t crc, const void *data, size_t bytes)
{
    using Function = uint32_t (*)(uint32_t, const void *, size_t);
    static const Function function = [] {
        void *handle = dlopen("libdeflate.so.0", RTLD_LAZY | RTLD_LOCAL);
        return handle ? reinterpret_cast<Function>(dlsym(handle, "libdeflate_crc32")) : nullptr;
    }();
    if (function) return function(crc, data, bytes);
    const auto *at = static_cast<const Bytef *>(data);
    uLong value = crc;
    while (bytes) {
        const size_t step = std::min<size_t>(bytes, 1u << 30);
        value = crc32_z(value, at, step);
        at += step;
        bytes -= step;
    }
    return uint32_t(value);
}

// --- Per-user cache ---------------------------------------------------------------------------------------

struct Entry {
    std::array<char, 8> magic;
    uint32_t version, reserved;
    Stamp stamp;
    uint64_t bytes;
    uint32_t crc, check;   // check: CRC-32 of the bytes before it
};
static_assert(sizeof(Entry) == 88 && std::is_trivially_copyable<Entry>::value, "binding cache entry layout");
constexpr std::array<char, 8> entry_magic = {'N', 'U', 'B', 'W', 'A', 'B', 'N', 'D'};
constexpr uint32_t entry_version = 1;

inline uint32_t entry_check(const Entry &e)
{
    return uint32_t(crc32_z(0, reinterpret_cast<const Bytef *>(&e), offsetof(Entry, check)));
}

inline bool trusted_directory(const struct stat &s)
{
    return S_ISDIR(s.st_mode) && s.st_uid == geteuid() && !(s.st_mode & (S_IWGRP | S_IWOTH));
}

// The cache directory, or "" when the cache is disabled or cannot be used.
inline std::string cache_path()
{
    const char *named = std::getenv("NUBWA_BINDING_CACHE");
    if (named && !std::strcmp(named, "0")) return "";
    if (named && *named) return named;
    const char *xdg = std::getenv("XDG_CACHE_HOME");
    if (xdg && xdg[0] == '/') return std::string(xdg) + "/nubwa/bindings";
    const char *home = std::getenv("HOME");
    if (home && home[0] == '/') return std::string(home) + "/.cache/nubwa/bindings";
    return "";
}

// Opens the cache directory (creating missing components 0700 when create is set) and returns a descriptor if
// the directory is trusted, else -1.
inline int open_cache(const std::string &path, bool create)
{
    if (path.empty()) return -1;
    if (create) {
        for (size_t at = 1; at <= path.size(); ++at) {
            if (at != path.size() && path[at] != '/') continue;
            const std::string part = path.substr(0, at);
            if (mkdir(part.c_str(), 0700) && errno != EEXIST) return -1;
        }
    }
    const int fd = open(path.c_str(), O_RDONLY | O_DIRECTORY | O_CLOEXEC);
    if (fd < 0) return -1;
    struct stat s{};
    if (fstat(fd, &s) || !trusted_directory(s)) {
        close(fd);
        return -1;
    }
    return fd;
}

inline std::string entry_name(const Stamp &key)
{
    char name[7 * 17 + 8];
    std::snprintf(name, sizeof(name), "%016" PRIx64 "-%016" PRIx64 "-%016" PRIx64 "-%016" PRIx64 "-%016" PRIx64
                  "-%016" PRIx64 "-%016" PRIx64, key[0], key[1], key[2], key[3], key[4], key[5], key[6]);
    return name;
}

inline bool cache_lookup(const Stamp &key, Content &out)
{
    const std::string path = cache_path();
    const int directory = open_cache(path, false);
    if (directory < 0) return false;
    const int fd = openat(directory, entry_name(key).c_str(), O_RDONLY | O_CLOEXEC | O_NOFOLLOW | O_NONBLOCK);
    close(directory);
    if (fd < 0) return false;
    Entry e{};
    struct stat s{};
    bool good = !fstat(fd, &s) && S_ISREG(s.st_mode) && s.st_uid == geteuid() &&
                !(s.st_mode & (S_IWGRP | S_IWOTH)) && s.st_size == off_t(sizeof(e)) &&
                pread(fd, &e, sizeof(e), 0) == ssize_t(sizeof(e));
    close(fd);
    good = good && e.magic == entry_magic && e.version == entry_version && !e.reserved && e.stamp == key &&
           e.bytes == key[2] && e.check == entry_check(e);
    if (good) out = {e.bytes, e.crc};
    return good;
}

inline void cache_store(const Stamp &key, const Content &content)
{
    const std::string path = cache_path();
    const int directory = open_cache(path, true);
    if (directory < 0) return;
    close(directory);
    Entry e{};
    e.magic = entry_magic;
    e.version = entry_version;
    e.stamp = key;
    e.bytes = content.bytes;
    e.crc = content.crc;
    e.check = entry_check(e);
    std::string staged = path + "/.entry.XXXXXX";
    const int fd = mkstemp(staged.data());
    if (fd < 0) return;
    bool good = !fchmod(fd, 0400);
    const auto *at = reinterpret_cast<const char *>(&e);
    size_t done = 0;
    while (good && done < sizeof(e)) {
        const ssize_t n = write(fd, at + done, sizeof(e) - done);
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) good = false;
        else done += size_t(n);
    }
    good = !close(fd) && good;
    if (!good || rename(staged.c_str(), (path + "/" + entry_name(key)).c_str())) unlink(staged.c_str());
}

// --- Results of this process -----------------------------------------------------------------------------

struct Memo {
    std::mutex lock;
    std::vector<std::pair<Stamp, Content>> entries;
    std::set<std::string> reported;
};

inline Memo &memo()
{
    static Memo m;
    return m;
}

inline bool memo_lookup(const Stamp &key, Content &out)
{
    Memo &m = memo();
    std::lock_guard<std::mutex> guard(m.lock);
    for (const auto &entry : m.entries)
        if (entry.first == key) {
            out = entry.second;
            return true;
        }
    return false;
}

inline void memo_store(const Stamp &key, const Content &content)
{
    Memo &m = memo();
    std::lock_guard<std::mutex> guard(m.lock);
    for (const auto &entry : m.entries)
        if (entry.first == key) return;
    m.entries.emplace_back(key, content);
}

// True the first time it is called with this message in this process.
inline bool first_report(const std::string &message)
{
    Memo &m = memo();
    std::lock_guard<std::mutex> guard(m.lock);
    return m.reported.insert(message).second;
}

// --- Content of a file -----------------------------------------------------------------------------------

inline bool read_exact(int fd, uint8_t *buffer, size_t bytes, uint64_t offset)
{
    while (bytes) {
        const ssize_t n = pread(fd, buffer, bytes, off_t(offset));
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) return false;
        buffer += n;
        offset += uint64_t(n);
        bytes -= size_t(n);
    }
    return true;
}

// CRC-32 of bytes [0, bytes) of fd in chunk_bytes pieces on up to `threads` workers.
inline bool compute_crc(int fd, uint64_t bytes, int threads, uint32_t &crc)
{
    const uint64_t chunks = bytes ? (bytes - 1) / chunk_bytes + 1 : 0;
    const unsigned workers = unsigned(std::max<uint64_t>(
        1, std::min<uint64_t>(chunks, uint64_t(std::clamp(threads, 1, int(max_threads))))));
    std::vector<uint32_t> part;
    try {
        part.assign(chunks, 0);
    } catch (...) {
        return false;
    }
    std::atomic<uint64_t> next{0};
    std::atomic<bool> ok{true};
    auto work = [&] {
        std::vector<uint8_t> buffer;
        try {
            buffer.resize(std::min<uint64_t>(chunk_bytes, bytes));
        } catch (...) {
            ok = false;
            return;
        }
        for (uint64_t i; ok.load(std::memory_order_relaxed) && (i = next.fetch_add(1)) < chunks;) {
            const uint64_t from = i * chunk_bytes;
            const size_t length = size_t(std::min<uint64_t>(chunk_bytes, bytes - from));
            if (!read_exact(fd, buffer.data(), length, from)) {
                ok = false;
                return;
            }
            part[i] = crc32_update(0, buffer.data(), length);
        }
    };
    std::vector<std::thread> pool;
    for (unsigned i = 1; i < workers; ++i) {
        try {
            pool.emplace_back(work);
        } catch (...) {
            break;   // the started workers and this thread finish the chunks
        }
    }
    work();
    for (auto &thread : pool) thread.join();
    if (!ok) return false;
    uLong total = 0;
    for (uint64_t i = 0; i < chunks; ++i)
        total = crc32_combine(total, part[i], z_off_t(std::min<uint64_t>(chunk_bytes, bytes - i * chunk_bytes)));
    crc = uint32_t(total);
    return true;
}

enum class Source { Computed, Cache, Memo };

// Size and CRC-32 of the open regular file fd, which must have the identity `expected` before and after it is
// read. Uses and fills this process's results and the per-user cache.
inline bool content(int fd, const Stamp &expected, int threads, Content &out, Source &source)
{
    Stamp before{};
    if (!stamp_fd(fd, before) || before != expected) return false;
    if (memo_lookup(before, out)) {
        source = Source::Memo;
        return true;
    }
    if (cache_lookup(before, out)) {
        memo_store(before, out);
        source = Source::Cache;
        return true;
    }
    uint32_t crc = 0;
    Stamp after{};
    if (!compute_crc(fd, before[2], threads, crc) || !stamp_fd(fd, after) || after != before) return false;
    out = {before[2], crc};
    source = Source::Computed;
    memo_store(before, out);
    cache_store(before, out);
    return true;
}

// As above for a path; `expected` is the identity the caller saw for it.
inline bool content(const char *path, const Stamp &expected, int threads, Content &out, Source &source)
{
    const int fd = open(path, O_RDONLY | O_CLOEXEC | O_NONBLOCK);
    if (fd < 0) return false;
    const bool good = content(fd, expected, threads, out, source);
    close(fd);
    return good;
}

// For builders: size and CRC-32 of the file at path, whose identity is returned in seen. Fills the caches, so
// that later builders and loaders on this host do not read the file again for the same identity.
inline bool measure(const char *path, int threads, Stamp &seen, Content &out)
{
    const int fd = open(path, O_RDONLY | O_CLOEXEC | O_NONBLOCK);
    if (fd < 0) return false;
    Source source;
    const bool good = stamp_fd(fd, seen) && content(fd, seen, threads, out, source);
    close(fd);
    return good;
}

inline bool measure(int fd, int threads, Stamp &seen, Content &out)
{
    Source source;
    return stamp_fd(fd, seen) && content(fd, seen, threads, out, source);
}

// --- Checking a sidecar's binding ------------------------------------------------------------------------

// One index file of a sidecar: its identity now (`current`, seen through fd if fd >= 0, else through path),
// and what the sidecar recorded at build time.
struct File {
    int fd = -1;
    const char *path = nullptr;
    Stamp current{}, recorded{};
    uint64_t bytes = 0;
    uint32_t crc = 0;
};

inline void legacy_hint(const char *sidecar)
{
    if (!first_report(std::string("legacy ") + sidecar)) return;
    std::fprintf(stderr, "[index-binding] %s: the index files differ in identity from the build, and this sidecar "
                 "was built by an older version that records only their identity; rebuild it with the current "
                 "tools to use it after copying or on another node\n", sidecar);
}

// Checks the files of one sidecar one by one; report() prints one line if any file was checked by content.
class Check {
    const char *sidecar_;
    int threads_;
    unsigned checked_ = 0, computed_ = 0, cached_ = 0;
    uint64_t computed_bytes_ = 0;
    double seconds_ = 0;

public:
    Check(const char *sidecar, int threads) : sidecar_(sidecar), threads_(threads) {}

    // True when the file has its recorded identity, or else its recorded size and CRC-32.
    bool file(const File &f)
    {
        if (f.current == f.recorded) return true;
        if (f.current[2] != f.bytes) return false;
        const auto started = std::chrono::steady_clock::now();
        Content c{};
        Source source = Source::Computed;
        const bool good = f.fd >= 0 ? content(f.fd, f.current, threads_, c, source)
                                    : f.path && content(f.path, f.current, threads_, c, source);
        seconds_ += std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
        if (!good || c.bytes != f.bytes || c.crc != f.crc) return false;
        ++checked_;
        if (source == Source::Computed) ++computed_, computed_bytes_ += c.bytes;
        else if (source == Source::Cache) ++cached_;
        return true;
    }

    void report() const
    {
        if (!checked_ || !first_report(std::string("verified ") + sidecar_)) return;
        char detail[160];
        if (computed_)
            std::snprintf(detail, sizeof(detail), "verified contents of %u file%s (%.2f GB read) in %.2f s",
                          checked_, checked_ == 1 ? "" : "s", double(computed_bytes_) / 1e9, seconds_);
        else if (cached_)
            std::snprintf(detail, sizeof(detail), "verified from cache");
        else
            std::snprintf(detail, sizeof(detail), "verified earlier in this run");
        std::fprintf(stderr, "[index-binding] %s: index files differ in identity from the build (copied, or another "
                     "node); %s\n", sidecar_, detail);
    }
};

// True when every file has its recorded identity, or else its recorded size and CRC-32. Prints one line for
// the sidecar when contents were checked and matched.
inline bool verify(const char *sidecar, std::vector<File> files, int threads)
{
    files.erase(std::remove_if(files.begin(), files.end(),
                               [](const File &f) { return f.current == f.recorded; }), files.end());
    if (files.empty()) return true;
    for (const auto &f : files)
        if (f.current[2] != f.bytes) return false;
    // Smallest first: a changed small file is found before the large ones are read.
    std::stable_sort(files.begin(), files.end(), [](const File &a, const File &b) { return a.bytes < b.bytes; });
    Check check(sidecar, threads);
    for (const auto &f : files)
        if (!check.file(f)) return false;
    check.report();
    return true;
}

// Builders: true when the file at path has identity `expected`; its size and CRC-32 are then in out.
inline bool record(const char *path, const Stamp &expected, int threads, Content &out)
{
    Source source;
    return content(path, expected, threads, out, source);
}

inline bool record(int fd, const Stamp &expected, int threads, Content &out)
{
    Source source;
    return content(fd, expected, threads, out, source);
}

} // namespace index_binding
#endif
