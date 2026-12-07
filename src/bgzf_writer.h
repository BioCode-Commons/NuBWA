#ifndef NUBWA_BGZF_WRITER_H
#define NUBWA_BGZF_WRITER_H

#include "bam_output.h"
#include <cstdint>
#include <cstdio>
#include <memory>
#include <vector>

class BgzfWriter : public BamOutput {
public:
    BgzfWriter(FILE *output, int level, int workers);
    ~BgzfWriter() override;

    void write(const void *data, size_t size) override;
    void finish();

private:
    struct State;
    std::unique_ptr<State> state_;
};

// Synchronous BGZF writer for a single independently compressed BAM range.
class BgzfRangeWriter {
public:
    BgzfRangeWriter(FILE *output, int level, uint64_t compressed_offset);
    BgzfRangeWriter(std::vector<char> &output, int level);
    ~BgzfRangeWriter();

    void write(const char *data, size_t size);
    uint64_t virtual_offset() const;
    uint64_t finish();

private:
    struct State;
    std::unique_ptr<State> state;
};

#endif
