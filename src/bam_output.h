#ifndef NUBWA_BAM_OUTPUT_H
#define NUBWA_BAM_OUTPUT_H

#include <cstddef>

[[noreturn]] void bam_fatal(const char *format, ...) __attribute__((format(printf, 1, 2)));

class BamOutput {
public:
    virtual ~BamOutput() = default;
    virtual void header_complete() {}
    virtual void write(const void *data, size_t size) = 0;
};

#endif
