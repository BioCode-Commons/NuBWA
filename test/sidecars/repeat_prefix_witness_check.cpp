#include "FMI_search.h"
#include "macro.h"
#include "repeat_prefix.h"

#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

static void require(bool good, const char *why)
{
    if (!good) throw std::runtime_error(why);
}

template<class T> static T load(const uint8_t *address)
{
    T result;
    memcpy(&result, address, sizeof(result));
    return result;
}

int main(int argc, char **argv)
{
    if (argc != 2) {
        fprintf(stderr, "usage: %s tiny-index-prefix\n", argv[0]);
        return 2;
    }
    try {
        const std::string index = argv[1];
        repeat_prefix::Mapping fm, text;
        require(fm.open((index + CP_FILENAME_SUFFIX).c_str()) && fm.size() >= 56 &&
                text.open((index + ".0123").c_str()), "cannot map tiny fixture");
        const uint64_t rows = load<uint64_t>(fm.data());
        require(rows == text.size() + 1 && rows <= 2000000, "witness oracle requires a tiny fixture");
        const uint64_t sentinel = load<uint64_t>(fm.data() + fm.size() - sizeof(uint64_t));
        uint64_t first[4];
        for (unsigned a = 0; a < 4; ++a) first[a] = 1 + load<uint64_t>(fm.data() + 8 * (a + 1));

        // Recover every row's absolute coordinate from the independent full LF cycle.
        std::vector<uint64_t> expected(rows, rows);
        uint64_t row = 0, first_legacy_sample = rows;
        for (uint64_t pos = rows - 1;; --pos) {
            require(row < rows && expected[row] == rows, "malformed LF cycle");
            expected[row] = pos;
            if (!(row & SA_COMPX_MASK)) first_legacy_sample = pos;
            if (!pos) break;
            const unsigned a = text.data()[pos - 1];
            require(a < 4, "invalid indexed base");
            const auto *tile = fm.data() + 48 + (row >> CP_SHIFT) * sizeof(CP_OCC);
            const unsigned offset = 63 - (row & CP_MASK);
            const uint64_t bits = load<uint64_t>(tile + 8 * (4 + a));
            require((bits >> offset) & 1, "BWT and text disagree");
            row = first[a] + load<uint64_t>(tile + 8 * a) +
                  __builtin_popcountll(bits & (~uint64_t(1) << offset));
        }
        require(row == sentinel, "LF cycle ended away from the sentinel");
        FMI_search search(argv[1]);
        search.load_index(1);
        require(uint64_t(search.reference_seq_len) == rows && uint64_t(search.sentinel_index) == sentinel,
                "application index geometry differs");
        uint64_t low_nonzero = 0;
        for (row = 0; row < rows; ++row) {
            uint64_t actual;
            require(search.repeat_witness_position(row, actual) && actual == expected[row],
                    "staged witness coordinate differs from full LF oracle");
            require(uint64_t(search.get_sa_entry_compressed(row)) == expected[row],
                    "scalar locator differs from full LF oracle");
            low_nonzero += actual > 0 && actual < first_legacy_sample;
        }
        uint64_t out;
        require(!search.repeat_witness_position(rows, out), "out-of-range row accepted");
        printf("rows=%lu sentinel=%lu empty_coordinate=%lu first_legacy_sample=%lu "
               "unprojected_nonzero=%lu exact=yes\n", rows, sentinel, expected[0], first_legacy_sample, low_nonzero);
    } catch (const std::exception &e) {
        fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
