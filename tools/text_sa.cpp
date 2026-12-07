#include "paired_fm_index.h"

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
    if (argc != 4 || argv[3][0] < '1' || argv[3][0] > '8' || argv[3][1] != '\0') {
        std::cerr << "Usage: nubwa-text-sa INDEX_PREFIX OUTPUT.text-sa WORKERS (1–8)\n";
        return 2;
    }
    try {
        const std::string prefix(argv[1]);
        const auto stamps = reference_stamps(prefix);
        const int workers = argv[3][0] - '0';
        // Also records the sizes and CRC-32s in the binding cache, for the other builders and the aligner.
        const auto fingerprint = fingerprint_reference(prefix, workers, &stamps);
        const LegacyFile legacy(prefix + CP_FILENAME_SUFFIX);
        TextSamples::SegmentBuild stats;
        stats.workers = workers;
        const auto text = TextSamples::build_stride_eight(legacy.view, false, stats);
        require(reference_stamps(prefix) == stamps, "index changed during sample construction");
        text.write_sidecar(argv[2], stamps, fingerprint);
        std::cout << "rows=" << text.rows() << " stride=" << text.stride() << " sample_bytes=" << text.locate_bytes() << '\n';
    } catch (const std::exception &error) {
        std::cerr << "nubwa-text-sa: " << error.what() << '\n';
        return 1;
    }
}
