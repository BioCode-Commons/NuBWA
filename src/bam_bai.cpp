#include "bam_bai.h"

#include <algorithm>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <htslib/hts.h>
#include <htslib/hts_endian.h>
#include <htslib/khash.h>

namespace {

KHASH_SET_INIT_INT(bai_bin)

constexpr uint32_t metadata_bin = 37450;

} // namespace

bool BamBai::fits_range_budget(size_t references, size_t parts)
{
    constexpr size_t range_budget = 256 << 20;
    return !parts || references <= range_budget / sizeof(Reference) / parts;
}

std::vector<BamBai::Chunk> &BamBai::Reference::chunks_for(uint32_t bin)
{
    auto [it, inserted] = bins.try_emplace(bin);
    if (inserted) bin_order.push_back(bin);
    return it->second;
}

void BamBai::add_chunk(std::vector<Chunk> &chunks, uint64_t first, uint64_t past)
{
    // Keep consecutive-record chunks until after parent-bin compaction.
    if (!chunks.empty() && chunks.back().past == first)
        chunks.back().past = past;
    else
        chunks.push_back({first, past});
}

void BamBai::add(int32_t tid, int64_t beg, int64_t end, bool mapped, uint64_t first, uint64_t past)
{
    if (tid < 0) {
        ++unplaced;
        return;
    }
    if (size_t(tid) >= refs.size() || beg >= (1LL << 29) || end > (1LL << 29))
        throw std::runtime_error("record exceeds BAI range; use --csi");

    beg = std::max<int64_t>(beg, 0);
    end = std::max<int64_t>(end, 1);
    auto &ref = refs[tid];
    if (ref.first == missing) ref.first = first;
    ref.past = past;
    if (mapped) ++ref.mapped;
    else ++ref.unmapped;

    const uint32_t bin = hts_reg2bin(beg, end, min_shift, levels);
    if (ref.current_bin != bin) {
        ref.current_bin = bin;
        ref.current_chunks = &ref.chunks_for(bin);
    }
    add_chunk(*ref.current_chunks, first, past);
    const size_t last = (end - 1) >> min_shift;
    if (ref.linear.size() <= last) ref.linear.resize(last + 1, missing);
    for (size_t i = beg >> min_shift; i <= last; ++i)
        if (ref.linear[i] == missing) ref.linear[i] = first;
}

void BamBai::finish_range(uint64_t previous_end, uint64_t end)
{
    if (previous_end == end) return;
    // A BGZF reader that consumes the last byte of a block reports the
    // start of the next block, including at a concatenation boundary.
    for (auto &ref : refs) {
        if (ref.past != previous_end || ref.first == missing) continue;
        ref.past = end;
        ref.current_chunks->back().past = end;
        break;
    }
}

void BamBai::append(const BamBai &range, uint64_t compressed_base)
{
    if (compressed_base >= (1ULL << 48)) throw std::runtime_error("BAM exceeds BGZF offset range");
    const uint64_t base = compressed_base << 16;
    unplaced += range.unplaced;
    for (size_t i = 0; i < refs.size(); ++i) {
        const auto &src = range.refs[i];
        if (src.first == missing) continue;
        auto &dest = refs[i];
        if (dest.first == missing) dest.first = base + src.first;
        dest.past = base + src.past;
        dest.mapped += src.mapped;
        dest.unmapped += src.unmapped;
        for (uint32_t bin : src.bin_order) {
            auto &chunks = dest.chunks_for(bin);
            for (const auto &chunk : src.bins.at(bin))
                add_chunk(chunks, base + chunk.first, base + chunk.past);
        }
        // Ranges arrive in BAM order. The first range to touch a window
        // supplies its earliest overlap, even when a read spans the cut.
        if (dest.linear.size() < src.linear.size()) dest.linear.resize(src.linear.size(), missing);
        for (size_t w = 0; w < src.linear.size(); ++w)
            if (dest.linear[w] == missing && src.linear[w] != missing)
                dest.linear[w] = base + src.linear[w];
    }
}

void BamBai::save(const std::string &path)
{
    std::ofstream out(path, std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    const auto write32 = [&](uint32_t value) {
        uint8_t bytes[4];
        u32_to_le(value, bytes);
        out.write(reinterpret_cast<const char *>(bytes), sizeof(bytes));
    };
    const auto write64 = [&](uint64_t value) {
        uint8_t bytes[8];
        u64_to_le(value, bytes);
        out.write(reinterpret_cast<const char *>(bytes), sizeof(bytes));
    };
    out.write("BAI\1", 4);
    write32(refs.size());
    for (auto &ref : refs) {
        const bool present = ref.first != missing;
        if (!present) {
            write32(0); // No bins.
            write32(0); // No linear offsets.
            continue;
        }

        // HTSlib serializes bins in khash bucket order. Reproduce its first
        // insertions and the two metadata inserts, including any final resize.
        std::unique_ptr<khash_t(bai_bin), decltype(&kh_destroy_bai_bin)>
            order(kh_init(bai_bin), kh_destroy_bai_bin);
        if (!order) throw std::bad_alloc();
        const auto insert = [&](uint32_t bin) {
            int status;
            kh_put(bai_bin, order.get(), bin, &status);
            if (status < 0) throw std::bad_alloc();
        };
        for (uint32_t bin : ref.bin_order) insert(bin);
        insert(metadata_bin);
        insert(metadata_bin);

        // Adapted from HTSlib compress_binning (see ext/LICENSE.htslib-bai).
        // Work from the leaves upward. Only fold into a parent that has
        // its own chunks, and test the span in compressed bytes.
        const auto by_first = [](const Chunk &a, const Chunk &b) { return a.first < b.first; };
        for (int level = levels; level > 0; --level) {
            const uint32_t start = hts_bin_first(level);
            for (auto k = kh_begin(order.get()); k != kh_end(order.get()); ++k) {
                if (!kh_exist(order.get(), k)) continue;
                const uint32_t bin = kh_key(order.get(), k);
                if (bin < start || bin == metadata_bin) continue;
                auto &chunks = ref.bins.at(bin);
                if (level < levels) std::sort(chunks.begin(), chunks.end(), by_first);
                if ((chunks.back().past >> 16) - (chunks.front().first >> 16) >= 65536) continue;
                auto parent = ref.bins.find(hts_bin_parent(bin));
                if (parent == ref.bins.end()) continue;
                parent->second.insert(parent->second.end(), chunks.begin(), chunks.end());
                ref.bins.erase(bin);
                kh_del(bai_bin, order.get(), k);
            }
        }

        write32(kh_size(order.get()));
        for (auto k = kh_begin(order.get()); k != kh_end(order.get()); ++k) {
            if (!kh_exist(order.get(), k)) continue;
            const uint32_t bin = kh_key(order.get(), k);
            write32(bin);
            if (bin == metadata_bin) {
                write32(2);
                write64(ref.first);
                write64(ref.past);
                write64(ref.mapped);
                write64(ref.unmapped);
                continue;
            }
            auto &chunks = ref.bins.at(bin);
            if (bin == 0) std::sort(chunks.begin(), chunks.end(), by_first);
            size_t kept = 1;
            for (size_t i = 1; i < chunks.size(); ++i) {
                auto &previous = chunks[kept - 1];
                if ((previous.past >> 16) >= (chunks[i].first >> 16))
                    previous.past = std::max(previous.past, chunks[i].past);
                else
                    chunks[kept++] = chunks[i];
            }
            if (kept > INT32_MAX) throw std::runtime_error("too many BAI chunks");
            write32(kept);
            for (size_t i = 0; i < kept; ++i) {
                write64(chunks[i].first);
                write64(chunks[i].past);
            }
        }
        // Fill gaps with the next occupied window, as HTSlib does.
        uint64_t offset = 0;
        for (auto it = ref.linear.rbegin(); it != ref.linear.rend(); ++it) {
            if (*it == missing) *it = offset;
            else offset = *it;
        }
        write32(ref.linear.size());
        for (uint64_t value : ref.linear) write64(value);
    }
    write64(unplaced);
    out.close();
}
