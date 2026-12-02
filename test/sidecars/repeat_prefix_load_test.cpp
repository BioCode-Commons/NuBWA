#include "repeat_prefix.h"

#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>

using namespace repeat_prefix;

enum class Fault { None, InterruptAndShort, Eof, Timestamp };
static Fault fault = Fault::None;
static std::atomic<bool> injected{false};
static int change_fd = -1;
static int create_limit = -1, create_calls = 0;

extern "C" int __real_pthread_create(pthread_t *, const pthread_attr_t *, void *(*)(void *), void *);
extern "C" int __wrap_pthread_create(pthread_t *thread, const pthread_attr_t *attr,
                                      void *(*entry)(void *), void *arg)
{
    if (create_limit >= 0 && create_calls++ >= create_limit) return EAGAIN;
    return __real_pthread_create(thread, attr, entry, arg);
}

extern "C" ssize_t __real_pread(int, void *, size_t, off_t);
extern "C" ssize_t __wrap_pread(int fd, void *buffer, size_t bytes, off_t offset)
{
    if (offset < off_t(sizeof(Header))) return __real_pread(fd, buffer, bytes, offset);
    if (fault == Fault::InterruptAndShort) {
        if (!injected.exchange(true)) {
            errno = EINTR;
            return -1;
        }
        bytes = std::min(bytes, size_t(32768));
    }
    if (fault == Fault::Eof && offset >= off_t(sizeof(Header) + (4u << 20))) {
        injected.store(true);
        return 0;
    }
    const auto n = __real_pread(fd, buffer, bytes, offset);
    if (fault == Fault::Timestamp && n > 0 && !injected.exchange(true)) {
        const timespec stamped[] = {{0, UTIME_OMIT}, {1, 0}};
        if (futimens(change_fd, stamped)) abort();
    }
    return n;
}

static void require(bool good, const char *why)
{
    if (!good) throw std::runtime_error(why);
}

static int decode(const Annotation &annotation, uint64_t p)
{
    return annotation.value(p, annotation.seek(p));
}

static void compare(const Annotation &expected, const Annotation &actual, uint64_t rows)
{
    for (uint64_t p = 0; p < rows; p += 6073)
        require(decode(expected, p) == decode(actual, p), "sample mismatch");
    require(decode(expected, rows - 1) == decode(actual, rows - 1), "sentinel mismatch");
    const uint64_t directory_count = samples(rows);
    for (unsigned workers : {2u, 4u, 8u})
        for (unsigned i = 1; i < workers; ++i) {
            const uint64_t p = directory_count * i / workers * step;
            for (uint64_t at = p - std::min(p, uint64_t(2)); at < std::min(rows, p + 3); ++at)
                require(decode(expected, at) == decode(actual, at), "sample seam mismatch");
        }
}

int main(int argc, char **argv)
{
    if (argc < 5) {
        fprintf(stderr, "usage: %s index-prefix good-sidecar disposable-copy malformed-sidecar...\n", argv[0]);
        return 2;
    }
    try {
        struct stat index;
        require(!stat((std::string(argv[1]) + ".bwt.2bit.64").c_str(), &index), "no index");
        Header header;
        {
            Mapping source;
            require(source.open(argv[2]) && source.size() > sizeof(header), "valid sidecar unavailable");
            memcpy(&header, source.data(), sizeof(header));
        }
        const uint64_t rows = header.rows, sentinel = header.sentinel;
        Annotation oracle;
        require(oracle.load(argv[2], rows, sentinel, index), "serial oracle rejected");
        for (int workers : {-1, 1, 2, 4, 8, 99}) {
            Annotation check;
            LoadTimes timing;
            require(check.load(argv[2], rows, sentinel, index, workers, &timing), "requested worker load failed");
            const unsigned expected = std::min<uint64_t>(
                (words(rows) * 8 + samples(rows) - 1) / (2u << 20) + 1, std::clamp(workers, 1, 8));
            require(timing.workers == expected && timing.readers == expected && timing.validators == expected,
                    "unexpected worker count");
            compare(oracle, check, rows);
            require(!check.load(argv[3], rows, sentinel, index, workers), "successful snapshot replaced");
            compare(oracle, check, rows);
        }

        for (int i = 4; i < argc; ++i)
            for (int workers : {1, 2, 4, 8}) {
                Annotation check;
                require(!check.load(argv[i], rows, sentinel, index, workers), "malformed file accepted");
                require(check.load(argv[2], rows, sentinel, index, workers), "failed object cannot retry");
                compare(oracle, check, rows);
            }

        const bool parallel = (words(rows) * 8 + samples(rows)) > (8u << 20);
        if (parallel) {
            for (int limit : {0, 1, 4}) {
                Annotation check;
                LoadTimes timing;
                create_calls = 0;
                create_limit = limit;
                require(check.load(argv[2], rows, sentinel, index, 4, &timing), "spawn failure did not degrade");
                create_limit = -1;
                require(timing.readers == unsigned(std::min(4, limit + 1)) &&
                        timing.validators == unsigned(limit == 4 ? 2 : 1), "spawn fallback counts");
                compare(oracle, check, rows);
            }

            Annotation retry;
            fault = Fault::Eof;
            injected.store(false);
            require(!retry.load(argv[3], rows, sentinel, index, 4) && injected, "late EOF accepted");
            fault = Fault::None;
            change_fd = open(argv[3], O_RDWR | O_CLOEXEC);
            require(change_fd >= 0 && !flock(change_fd, LOCK_EX | LOCK_NB), "failed loader retained shared lock");
            require(!flock(change_fd, LOCK_UN), "cannot release test lock");

            fault = Fault::Timestamp;
            injected.store(false);
            require(!retry.load(argv[3], rows, sentinel, index, 4) && injected, "source stamp change accepted");
            fault = Fault::InterruptAndShort;
            injected.store(false);
            require(retry.load(argv[3], rows, sentinel, index, 4) && injected, "cannot retry EINTR and short reads");
            fault = Fault::None;
            compare(oracle, retry, rows);
            require(flock(change_fd, LOCK_EX | LOCK_NB) && errno == EWOULDBLOCK, "live loader lost shared lock");
            require(!ftruncate(change_fd, 0), "cannot truncate disposable source");
            close(change_fd);
            require(!retry.load(argv[2], rows, sentinel, index, 4), "snapshot replaced after truncation");
            compare(oracle, retry, rows);
        }
        auto wrong = index;
        ++wrong.st_mtim.tv_sec;
        Annotation identity;
        require(!identity.load(argv[2], rows, sentinel, wrong, 4), "changed index stamp accepted");
        require(identity.load(argv[2], rows, sentinel, index, 4), "index identity retry failed");
        compare(oracle, identity, rows);
        printf("rows=%lu malformed=%d parallel_controls=%d all=PASS\n",
               static_cast<unsigned long>(rows), argc - 4, parallel);
    } catch (const std::exception &e) {
        fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
