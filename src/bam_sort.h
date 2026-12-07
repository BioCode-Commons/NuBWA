#ifndef NUBWA_BAM_SORT_H
#define NUBWA_BAM_SORT_H

#include "bam_output.h"
#include "bwa.h"

#include <cstdint>
#include <memory>
#include <optional>
#include <string>

struct RunTrace;

class BamSorter final : public BamOutput {
public:
    BamSorter(std::string scratch, size_t memory, RunTrace *trace = nullptr,
              std::optional<size_t> arena_memory = 0, int workers = 1);
    ~BamSorter() override;

    void write(const void *data, size_t size) override;
    void header_complete() override;
    bool collects_blocks() const;
    // Memory the aligner may still add after the first batch's measurement.
    // Call before the first begin_batch; it lowers the automatic budget.
    void set_aligner_reserve(size_t bytes);
    void begin_batch();
    // Tests: drain an arena only once it is full, not from half the budget.
    void set_full_drains_only();
    // Tests: sort-key bytes charged to the arena budget, beside the slabs.
    size_t key_charge() const;
    // The input carries the same size prefix as a per-read BAM buffer. Keep
    // ownership unless append_block returns the input pointer for spill.
    char *append_block(int worker, char *data, size_t size, size_t records);
    void finish_batch(bseq1_t *reads, size_t count, size_t stride);
    // Retains the arena block held in the slot of a block's first read, in read
    // order, while workers may still append other blocks. Returns false and
    // leaves the slot when the block needs finish_batch.
    bool commit_block(bseq1_t &first);
    void finish(const std::string &bam, const std::string &index, int level, int threads, bool csi);

private:
    struct State;
    std::unique_ptr<State> state;
};

#endif
