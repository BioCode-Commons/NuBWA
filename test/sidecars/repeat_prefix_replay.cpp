#include "FMI_search.h"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

struct Block {
    std::vector<uint8_t> query;
    std::vector<bseq1_t> reads;
    std::vector<int32_t> offset;
    std::vector<SMEM> parents;
    int max_length = 0;
};

struct Pass {
    std::vector<int32_t> pivots, thresholds, read_ids;
    std::vector<int64_t> parent_ids;
    std::vector<SMEM> output;

    void gather(const Block &block, int min_seed, bool repeat) {
        const int split_length = int(min_seed * 1.5 + .499);
        pivots.clear();
        thresholds.clear();
        read_ids.clear();
        parent_ids.clear();
        for (size_t i = 0; i < block.parents.size(); ++i) {
            const SMEM &p = block.parents[i];
            if (p.n + 1 - p.m < unsigned(split_length) || p.s > 10) continue;
            pivots.push_back((uint64_t(p.m) + p.n + 1) / 2);
            thresholds.push_back(p.s + 1);
            read_ids.push_back(p.rid);
            if (repeat) parent_ids.push_back(i);
        }
    }

    int64_t run(FMI_search &fm, Block &block, int min_seed, bool repeat, bool stock,
                size_t first, size_t count) {
        int64_t n = 0;
        if (stock) {
            fm.getSMEMsOnePosOneThread(block.query.data(), pivots.data() + first,
                thresholds.data() + first, read_ids.data() + first, count, count,
                block.reads.data(), block.offset.data(), block.max_length, min_seed,
                output.data(), &n);
        } else if (repeat) {
            fm.getSMEMsOnePosRepeat(block.query.data(), pivots.data() + first,
                thresholds.data() + first, read_ids.data() + first, count,
                block.reads.data(), block.offset.data(), block.max_length, min_seed,
                output.data(), &n, block.parents.data(), parent_ids.data() + first);
        } else {
            fm.getSMEMsOnePosBatched(block.query.data(), pivots.data() + first,
                thresholds.data() + first, read_ids.data() + first, count,
                block.reads.data(), block.offset.data(), block.max_length, min_seed,
                output.data(), &n);
        }
        return n;
    }
};

static bool equal(const SMEM &a, const SMEM &b)
{
    return std::tie(a.rid, a.m, a.n, a.k, a.l, a.s) ==
           std::tie(b.rid, b.m, b.n, b.k, b.l, b.s);
}

static std::vector<Block> read_blocks(const char *path)
{
    std::ifstream fq(path);
    if (!fq) throw std::runtime_error("cannot open FASTQ");
    std::vector<Block> blocks;
    std::string name, sequence, plus, quality;
    while (std::getline(fq, name)) {
        if (!std::getline(fq, sequence) || !std::getline(fq, plus) ||
            !std::getline(fq, quality) || name.empty() || name[0] != '@' ||
            plus.empty() || plus[0] != '+' || quality.size() != sequence.size() ||
            sequence.empty() || sequence.size() > 100000)
            throw std::runtime_error("malformed or unsupported FASTQ record");
        if (blocks.empty() || blocks.back().reads.size() == 512) blocks.emplace_back();
        Block &b = blocks.back();
        b.max_length = std::max(b.max_length, int(sequence.size()));
        b.offset.push_back(b.query.size());
        bseq1_t record{};
        record.l_seq = sequence.size();
        b.reads.push_back(record);
        for (char a : sequence) {
            const char *bases = "ACGT";
            const char *code = strchr(bases, a);
            b.query.push_back(code ? code - bases : 4);
        }
    }
    if (blocks.empty()) throw std::runtime_error("empty FASTQ");
    return blocks;
}

static unsigned verify(FMI_search &fm, Block &b, Pass &p, int min_seed, bool individual)
{
    p.gather(b, min_seed, false);
    unsigned jobs = p.pivots.size();
    if (!jobs) return 0;
    const int64_t n = p.run(fm, b, min_seed, false, true, 0, jobs);
    const std::vector<SMEM> expected(p.output.begin(), p.output.begin() + n);
    const auto next = p.pivots;
    for (bool repeat : {false, true}) {
        p.gather(b, min_seed, repeat);
        const int64_t observed = p.run(fm, b, min_seed, repeat, false, 0, jobs);
        if (next != p.pivots || observed != n ||
            !std::equal(expected.begin(), expected.end(), p.output.begin(), equal))
            throw std::runtime_error("ordered block output or next pivot differs");
    }
    if (!individual) return jobs;
    p.gather(b, min_seed, true);
    const auto pivots = p.pivots;
    for (unsigned job = 0; job < jobs; ++job) {
        const int64_t m = p.run(fm, b, min_seed, false, true, job, 1);
        const int32_t next_pivot = p.pivots[job];
        const std::vector<SMEM> item(p.output.begin(), p.output.begin() + m);
        p.pivots[job] = pivots[job];
        if (p.run(fm, b, min_seed, true, false, job, 1) != m ||
            p.pivots[job] != next_pivot ||
            !std::equal(item.begin(), item.end(), p.output.begin(), equal))
            throw std::runtime_error("individual pass-2 item differs");
    }
    return jobs;
}

int main(int argc, char **argv)
{
    if (argc != 7) {
        std::cerr << "usage: " << argv[0]
                  << " index sidecar reads.fq min-seed repeats eviction-MiB\n";
        return 2;
    }
    try {
        if (setenv("BWAOPT_REPEAT_PREFIX", argv[2], 1))
            throw std::runtime_error("cannot set annotation path");
        const int min_seed = std::max(1, atoi(argv[4]));
        const int repetitions = std::max(0, atoi(argv[5]));
        const int evict = std::max(0, atoi(argv[6]));
        FMI_search fm(argv[1]);
        fm.load_index(1);
        if (!fm.repeat_reseed_enabled()) throw std::runtime_error("annotation unavailable");
        auto blocks = read_blocks(argv[3]);
        Pass pass;
        unsigned jobs = 0, reads = 0;
        size_t output_capacity = 0;
        for (Block &b : blocks) {
            reads += b.reads.size();
            b.parents.resize(b.query.size() * 2);
            int64_t count = 0;
            fm.getSMEMsAllPosBatched(b.query.data(), b.reads.size(), b.reads.data(),
                b.offset.data(), b.max_length, min_seed, b.parents.data(), &count);
            b.parents.resize(count);
            pass.gather(b, min_seed, false);
            output_capacity = std::max(output_capacity, size_t(b.max_length) * pass.pivots.size());
        }
        pass.output.resize(std::max(output_capacity, size_t(1)));
        for (Block &b : blocks)
            jobs += verify(fm, b, pass, min_seed, !repetitions);
        std::cout << "verified_reads=" << reads << " verified_items=" << jobs << " blocks=" << blocks.size()
                  << " eviction_MiB=" << evict << "\n";

        std::vector<uint64_t> eviction(size_t(evict) * 1024 * 1024 / 8, 1);
        volatile uint64_t *touch = eviction.data();
        uint64_t checksum = 0;
        auto measure = [&](bool repeat) {
            for (size_t i = 0; i < eviction.size(); i += 8) checksum += touch[i];
            const auto begin = std::chrono::steady_clock::now();
            int64_t n = 0;
            for (Block &b : blocks) {
                pass.gather(b, min_seed, repeat);
                if (!pass.pivots.empty())
                    n += pass.run(fm, b, min_seed, repeat, false, 0, pass.pivots.size());
            }
            const auto end = std::chrono::steady_clock::now();
            checksum += n;
            return std::chrono::duration<double, std::milli>(end - begin).count();
        };
        if (repetitions) {
            measure(false);
            measure(true);
        }
        for (int r = 0; r < repetitions; ++r) {
            double ms[2];
            ms[r % 2] = measure(r % 2);
            ms[1 - r % 2] = measure(1 - r % 2);
            std::cout << "pair=" << r + 1 << " native_ms=" << ms[0] << " repeat_ms=" << ms[1]
                      << " ratio=" << ms[1] / ms[0] << "\n";
        }
        if (repetitions) std::cout << "checksum=" << checksum << "\n";
    } catch (const std::exception &e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
