#pragma once

#include <cstdint>
#include <memory>
#include "read_source.h"

struct RunTrace;

struct SraSpot {
    // Each record owns a single allocation starting at name.
    bseq1_t reads[2]{};
    unsigned count = 0;

    SraSpot() = default;
    ~SraSpot();
    SraSpot(SraSpot &&other) noexcept;
    SraSpot &operator=(SraSpot &&other) noexcept;
};

class SraReader : public ReadSource {
public:
    SraReader(const char *path, unsigned threads, bool comments, RunTrace *trace = nullptr);
    ~SraReader() override;
    bool next(SraSpot &spot);
    bool next_pair(bseq1_t (&reads)[2]) override;
    uint64_t dropped_orphans() const { return orphans_; }

private:
    struct State;
    std::unique_ptr<State> state_;
    uint64_t orphans_ = 0;
};
