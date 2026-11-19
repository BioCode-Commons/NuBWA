#include "repeat_prefix.h"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>

using Clock = std::chrono::steady_clock;

int main(int argc, char **argv)
{
    if (argc != 4) {
        fprintf(stderr, "usage: %s index-prefix sidecar workers\n", argv[0]);
        return 2;
    }
    const std::string fm = std::string(argv[1]) + ".bwt.2bit.64";
    int fd = open(fm.c_str(), O_RDONLY | O_CLOEXEC);
    if (fd < 0) { perror("open FM header"); return 1; }
    struct stat index;
    uint64_t rows, sentinel;
    const bool header_ok = !fstat(fd, &index) && index.st_size >= 16 &&
        pread(fd, &rows, sizeof(rows), 0) == sizeof(rows) &&
        pread(fd, &sentinel, sizeof(sentinel), index.st_size - sizeof(sentinel)) == sizeof(sentinel);
    close(fd);
    if (!header_ok) { fprintf(stderr, "cannot read original FM header and sentinel\n"); return 1; }

    repeat_prefix::Annotation annotation;
    repeat_prefix::LoadTimes timing;
    const int workers = atoi(argv[3]);
    const auto started = Clock::now();
    if (!annotation.load(argv[2], rows, sentinel, index, workers, &timing)) {
        fprintf(stderr, "annotation rejected\n");
        return 1;
    }
    const auto ended = Clock::now();
    uint64_t probe = 0;
    for (uint64_t p : {uint64_t(0), rows / 2, rows - 1}) {
        const int value = annotation.value(p, annotation.seek(p));
        if (value < 0) return 1;
        probe = 256 * probe + value;
    }
    printf("requested=%d workers=%u readers=%u validators=%u rows=%lu "
           "copy_max_ms=%.3f crc_max_ms=%.3f payload_wall_ms=%.3f layout_wall_ms=%.3f "
           "load_wall_ms=%.3f probe=%lu\n", workers, timing.workers, timing.readers, timing.validators,
           static_cast<unsigned long>(rows), timing.copy_ms, timing.crc_ms,
           timing.payload_ms, timing.layout_ms,
           std::chrono::duration<double, std::milli>(ended - started).count(),
           static_cast<unsigned long>(probe));
}
