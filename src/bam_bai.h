#ifndef NUBWA_BAM_BAI_H
#define NUBWA_BAM_BAI_H

#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <string>
#include <vector>

class BamBai {
public:
    explicit BamBai(size_t references) : refs(references) {}
    BamBai(const BamBai &) = delete;
    BamBai(BamBai &&) = default;

    static bool fits_range_budget(size_t references, size_t parts);

    void add(int32_t tid, int64_t beg, int64_t end, bool mapped, uint64_t first, uint64_t past);
    void finish_range(uint64_t previous_end, uint64_t end);
    void append(const BamBai &range, uint64_t compressed_base);
    void save(const std::string &path);

private:
    static constexpr int min_shift = 14;
    static constexpr int levels = 5;
    static constexpr uint64_t missing = std::numeric_limits<uint64_t>::max();

    struct Chunk {
        uint64_t first, past;
    };

    struct Reference {
        uint64_t first = missing, past = 0, mapped = 0, unmapped = 0;
        std::map<uint32_t, std::vector<Chunk>> bins;
        std::vector<uint32_t> bin_order;
        std::vector<Chunk> &chunks_for(uint32_t bin);
        uint32_t current_bin = UINT32_MAX;
        std::vector<Chunk> *current_chunks = nullptr;
        std::vector<uint64_t> linear;
    };

    static void add_chunk(std::vector<Chunk> &chunks, uint64_t first, uint64_t past);

    std::vector<Reference> refs;
    uint64_t unplaced = 0;
};

#endif
