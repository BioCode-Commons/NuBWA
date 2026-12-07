#include "full_fm_index.h"
#include <algorithm>
#include <sched.h>
#include <cstdlib>

#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

using namespace paired_fm;

void require(bool condition, const char *message)
{
    if (!condition) throw std::runtime_error(message);
}

struct LegacyFile {
    std::unique_ptr<CP_OCC, decltype(&_mm_free)> checkpoints{nullptr, _mm_free};
    std::vector<uint32_t> low;
    std::vector<int8_t> high;
    LegacyView view{};

    explicit LegacyFile(const std::string &path)
    {
        std::ifstream in(path, std::ios::binary | std::ios::ate);
        require(bool(in), "cannot open BWA-MEM2 index");
        const auto length = in.tellg();
        in.seekg(0);
        auto read = [&](auto *data, size_t count) {
            require(bool(in.read(reinterpret_cast<char *>(data), count * sizeof(*data))), "truncated index");
        };
        read(&view.rows, 1);
        require(view.rows > 1 && view.rows <= 0x7fffffffffULL, "invalid row count");
        read(view.first.data(), view.first.size());
        for (auto &count : view.first) {
            require(count < view.rows, "invalid cumulative count");
            ++count;
        }
        const size_t tiles = (view.rows >> CP_SHIFT) + 1;
        const size_t samples = (view.rows >> SA_COMPX) + 1;
        require(length == static_cast<std::streamoff>(7 * sizeof(Row) +
                tiles * sizeof(CP_OCC) + samples * (sizeof(uint32_t) + sizeof(int8_t))), "unexpected index size");
        checkpoints.reset(static_cast<CP_OCC *>(_mm_malloc(tiles * sizeof(CP_OCC), 64)));
        require(bool(checkpoints), "cannot allocate checkpoints");
        low.resize(samples);
        high.resize(samples);
        read(checkpoints.get(), tiles);
        read(high.data(), samples);
        read(low.data(), samples);
        read(&view.sentinel, 1);
        view.occ = checkpoints.get();
        view.sa_low = low.data();
        view.sa_high = high.data();
    }
};

} // namespace

int main(int argc, char **argv)
{
    unsigned seed_k = 14;
    if (argc == 5 && std::string(argv[3]) == "--seed-table-k") {
        char *end = nullptr;
        const unsigned long value = std::strtoul(argv[4], &end, 10);
        if (argv[4][0] && end && !*end && value >= 1 && value <= 14) seed_k = static_cast<unsigned>(value);
        else seed_k = 0;
    } else if (argc != 3) seed_k = 0;
    if (!seed_k) {
        std::cerr << "Usage: nubwa-full-index INDEX_PREFIX OUTPUT.full-index [--seed-table-k K]\n"
                     "K must be between 1 and 14 (default: 14).\n";
        return 2;
    }
    try {
        std::cerr << "[full-index-build] seed_k=" << seed_k
                  << " seed_bytes=" << (uint64_t{16} << (2 * seed_k))
                  << " internal_k10_bytes=" << (seed_k == 10 ? 0 : (uint64_t{16} << 20)) << '\n';
        const std::string prefix(argv[1]);
        const auto stamps = reference_stamps(prefix);
        cpu_set_t allowed;
        const int cpus = sched_getaffinity(0, sizeof(allowed), &allowed) == 0 ? CPU_COUNT(&allowed) : 1;
        const auto fingerprint = fingerprint_reference(prefix, std::clamp(cpus, 1, 8), &stamps);
        const LegacyFile legacy(prefix + CP_FILENAME_SUFFIX);
        const auto index = FullIndex::build(legacy.view, seed_k);
        require(reference_stamps(prefix) == stamps, "index changed during full-index construction");
        index.write_sidecar(argv[2], stamps, fingerprint);
        std::cout << "rows=" << index.rows() << " sa_bits=" << index.bit_width()
                  << " sa_bytes=" << index.locate_bytes() << " rank_bytes=" << index.rank_bytes()
                  << " seed_k=" << index.seed_table_k() << " seed_bytes=" << index.seed_table_bytes()
                  << " internal_k10_bytes=" << index.internal_seed_table_bytes()
                  << " internal_k10_shared=" << (index.seed_table_k() == 10) << '\n';
    } catch (const std::exception &error) {
        std::cerr << "nubwa-full-index: " << error.what() << '\n';
        return 1;
    }
}
