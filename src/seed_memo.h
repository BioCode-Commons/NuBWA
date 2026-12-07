#ifndef NUBWA_SEED_MEMO_H
#define NUBWA_SEED_MEMO_H

#include <array>
#include <atomic>
#include <bitset>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <vector>

#include "bwamem.h"

namespace seed_memo {

constexpr int min_reseed_intervals = 100;
constexpr size_t entry_limit = 1024 * 1024;
constexpr size_t byte_limit = 64 * 1024 * 1024;
constexpr size_t entry_count_limit = 4096;

// Sample the ends and middle for a cheap negative lookup. Matches always
// require an exact comparison of the complete encoded read.
inline uint64_t fingerprint(const bseq1_t &read)
{
    uint64_t first = 0, middle = 0, last = 0;
    const size_t len = read.l_seq;
    if (len >= sizeof(uint64_t)) {
        const size_t tail = len - sizeof(uint64_t);
        std::memcpy(&first, read.seq, sizeof(first));
        std::memcpy(&middle, read.seq + tail / 2, sizeof(middle));
        std::memcpy(&last, read.seq + tail, sizeof(last));
    } else if (len) {
        std::memcpy(&first, read.seq, len);
    }
    uint64_t hash = first * 0x9e3779b185ebca87ULL ^ middle * 0xc2b2ae3d27d4eb4fULL ^
                    last * 0x165667b19e3779f9ULL ^ len;
    hash ^= hash >> 33;
    hash *= 0xff51afd7ed558ccdULL;
    return hash ^ (hash >> 33);
}

struct Stream {
    std::vector<SMEM> intervals;
    std::vector<int64_t> coordinates;

    size_t bytes() const
    {
        return intervals.capacity() * sizeof(SMEM) + coordinates.capacity() * sizeof(int64_t);
    }
};

struct Entry {
    uint64_t hash = 0;
    std::vector<char> key;
    Stream stream;
    std::vector<mem_chain_t> chains;
    std::vector<mem_seed_t> seeds;
    int pass1 = 0;
    size_t reservation = 0;

    size_t bytes() const
    {
        return sizeof(Entry) + key.capacity() + stream.bytes() + chains.capacity() * sizeof(mem_chain_t) +
               seeds.capacity() * sizeof(mem_seed_t);
    }

    bool matches(const bseq1_t &read, uint64_t probe) const
    {
        return hash == probe && key.size() == size_t(read.l_seq) &&
               (key.empty() || std::memcmp(key.data(), read.seq, key.size()) == 0);
    }

    bool fits(size_t count, size_t width) const
    {
        const size_t used = bytes();
        return used <= entry_limit && count <= (entry_limit - used) / width;
    }

    bool save_chains(const mem_chain_v &source)
    {
        size_t nseeds = 0;
        for (size_t i = 0; i < source.n; ++i) nseeds += source.a[i].n;
        if (!fits(source.n, sizeof(mem_chain_t))) return false;
        const size_t chain_bytes = source.n * sizeof(mem_chain_t);
        if (nseeds > (entry_limit - bytes() - chain_bytes) / sizeof(mem_seed_t)) return false;

        chains.reserve(source.n);
        seeds.reserve(nseeds);
        for (size_t i = 0; i < source.n; ++i) {
            mem_chain_t chain = source.a[i];
            chain.seqid = 0;
            chain.cseed = 0;
            if (chain.n) seeds.insert(seeds.end(), chain.seeds, chain.seeds + chain.n);
            chain.seeds = nullptr;
            chains.push_back(chain);
        }
        return bytes() <= entry_limit;
    }

    bool restore(mem_chain_v &dest, int rid) const
    {
        if (chains.empty()) return true;
        static_assert(alignof(mem_chain_t) >= alignof(mem_seed_t));
        const size_t chain_bytes = chains.size() * sizeof(mem_chain_t);
        auto *data = static_cast<mem_chain_t *>(std::malloc(chain_bytes + seeds.size() * sizeof(mem_seed_t)));
        if (!data) return false;
        auto *copy = reinterpret_cast<mem_seed_t *>(data + chains.size());
        if (!seeds.empty()) std::memcpy(copy, seeds.data(), seeds.size() * sizeof(mem_seed_t));
        for (size_t i = 0; i < chains.size(); ++i) {
            data[i] = chains[i];
            data[i].seqid = rid;
            // Seed storage shares the chain array allocation, as with borrowed seeds.
            data[i].m = SEEDS_PER_CHAIN;
            data[i].seeds = copy;
            copy += data[i].n;
        }
        dest.n = dest.m = chains.size();
        dest.a = data;
        return true;
    }
};

} // namespace seed_memo

struct SeedMemo {
    explicit SeedMemo(bool verify_, size_t max_entries_, uint64_t hash_mask_)
        : verify(verify_), max_entries(max_entries_), hash_mask(hash_mask_) {}
    ~SeedMemo()
    {
        for (const auto &slot : table) delete slot.load(std::memory_order_relaxed);
    }

    const seed_memo::Entry *find(const bseq1_t &read) const
    {
        return probe(read, seed_memo::fingerprint(read) & hash_mask);
    }

    seed_memo::Entry *reserve(const bseq1_t &read)
    {
        using namespace seed_memo;
        if (size_t(read.l_seq) > entry_limit - sizeof(Entry)) return nullptr;
        const uint64_t hash = fingerprint(read) & hash_mask;
        std::lock_guard<std::mutex> lock(writers);
        if (entries + reservations >= max_entries ||
            sizeof(*this) + used + (reservations + 1) * entry_limit > byte_limit ||
            probe(read, hash)) return nullptr;
        size_t vacancy = staging.size();
        for (size_t i = 0; i < staging.size(); ++i) {
            if (staging[i] && staging[i]->matches(read, hash)) return nullptr;
            if (!staging[i] && vacancy == staging.size()) vacancy = i;
        }
        if (vacancy == staging.size()) return nullptr;

        try {
            auto entry = std::make_unique<Entry>();
            entry->hash = hash;
            entry->key.assign(read.seq, read.seq + read.l_seq);
            entry->reservation = vacancy;
            ++reservations;
            return staging[vacancy] = entry.release();
        } catch (const std::bad_alloc &) {
            return nullptr;
        }
    }

    void complete(seed_memo::Entry *pending, bool publish)
    {
        using namespace seed_memo;
        std::lock_guard<std::mutex> lock(writers);
        std::unique_ptr<Entry> entry(pending);
        staging[entry->reservation] = nullptr;
        --reservations;
        if (!publish || entry->bytes() > entry_limit) return;

        // This exact key has one writer. Occupied slots never move or change.
        size_t i = entry->hash & (table.size() - 1);
        while (table[i].load(std::memory_order_relaxed)) i = (i + 1) & (table.size() - 1);
        used += entry->bytes();
        table[i].store(entry.release(), std::memory_order_release);
        if (++entries == 1) populated.store(true, std::memory_order_release);
        if (entries == max_entries || sizeof(*this) + used + entry_limit > byte_limit)
            accepting.store(false, std::memory_order_relaxed);
    }

    size_t bytes() const { return sizeof(*this) + used; }
    size_t size() const { return entries; }

    const bool verify;
    std::atomic<bool> populated{false}, accepting{true};
    std::atomic<uint64_t> candidates{0}, hits{0}, verified{0};

private:
    const seed_memo::Entry *probe(const bseq1_t &read, uint64_t hash) const
    {
        size_t i = hash & (table.size() - 1);
        for (;;) {
            const auto *entry = table[i].load(std::memory_order_acquire);
            if (!entry || entry->matches(read, hash)) return entry;
            i = (i + 1) & (table.size() - 1);
        }
    }

    const size_t max_entries;
    const uint64_t hash_mask;
    static_assert(std::atomic<const seed_memo::Entry *>::is_always_lock_free);
    std::array<std::atomic<const seed_memo::Entry *>, 2 * seed_memo::entry_count_limit> table{};
    std::mutex writers;
    // Each in-progress capture reserves its full entry allowance.
    std::array<seed_memo::Entry *, seed_memo::byte_limit / seed_memo::entry_limit> staging{};
    size_t used = 0, entries = 0, reservations = 0;
};

namespace seed_memo {

struct Block {
    std::bitset<BATCH_SIZE> hits, pending;
    std::array<const Entry *, BATCH_SIZE> replay;
    std::array<Entry *, BATCH_SIZE> staged;
    int last_hit = -1, max_hit_length = 0;
    int64_t hit_pass1 = 0;
    int candidates = 0;
    SeedMemo *admissions = nullptr;
    std::vector<Stream> *audit = nullptr;

    Entry *capture(int rid) const { return pending[rid] ? staged[rid] : nullptr; }

    void complete(int rid, bool publish)
    {
        admissions->complete(staged[rid], publish);
        pending.reset(rid);
    }

    void discard(int nseq)
    {
        if (pending.any())
            for (int l = 0; l < nseq; ++l)
                if (pending[l]) complete(l, false);
    }
};

} // namespace seed_memo

#endif
