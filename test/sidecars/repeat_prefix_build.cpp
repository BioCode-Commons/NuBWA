#include "repeat_prefix.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string>
#include <vector>

using namespace repeat_prefix;

static uint64_t load64(const uint8_t *p)
{
    uint64_t n;
    memcpy(&n, p, sizeof(n));
    return n;
}

static uint32_t load32(const uint8_t *p)
{
    uint32_t n;
    memcpy(&n, p, sizeof(n));
    return n;
}

static uint32_t lcp(const uint8_t *text, uint32_t end, uint32_t a, uint32_t b, uint32_t known)
{
    const uint32_t limit = std::min<uint32_t>(cap, end - std::max(a, b));
    while (known + 8 <= limit) {
        uint64_t different = load64(text + a + known) ^ load64(text + b + known);
        if (different) return known + __builtin_ctzll(different) / 8;
        known += 8;
    }
    while (known < limit && text[a + known] == text[b + known]) ++known;
    return known;
}

static void build(const char *prefix, const char *output, bool verify)
{
    auto start = std::chrono::steady_clock::now();
    Mapping fm, text;
    struct stat identity;
    if (!fm.open((std::string(prefix) + ".bwt.2bit.64").c_str(), &identity) ||
        !text.open((std::string(prefix) + ".0123").c_str()))
        throw std::runtime_error("cannot map FM index and indexed text");
    if (fm.size() < 56) throw std::runtime_error("truncated FM index");
    const uint64_t n = load64(fm.data());
    const uint64_t limit = 100000000;
    if (n != text.size() + 1 || n > limit)
        throw std::runtime_error("test builder accepts at most 100 million suffix rows");
    const uint64_t checkpoints = (n / 64 + 1) * 64;
    const uint64_t sample_count = n / 8 + 1;
    if (fm.size() != 48 + checkpoints + 5 * sample_count + 8)
        throw std::runtime_error("compressed FM index has unexpected size");
    const uint8_t *tiles = fm.data() + 48;
    const uint8_t *sample_hi = tiles + checkpoints;
    const uint8_t *sample_lo = sample_hi + sample_count;
    const uint64_t sentinel = load64(sample_lo + 4 * sample_count);
    uint64_t first[4];
    for (int a = 0; a < 4; ++a)
        first[a] = 1 + load64(fm.data() + 8 * (a + 1));

    // Start at the sentinel-only suffix and walk LF exactly once. Confirm
    // each text byte and each used stock row sample against that same walk.
    std::vector<uint32_t> sa(n), rank(n);
    uint64_t row = 0;
    for (uint64_t pos = n - 1;; --pos) {
        if (row >= n || (row == sentinel) != (pos == 0) || (row == 0) != (pos == n - 1))
            throw std::runtime_error("invalid LF cycle");
        sa[row] = pos;
        rank[pos] = row;
        if (row % 8 == 0 &&
            ((uint64_t(sample_hi[row / 8]) << 32) | load32(sample_lo + 4 * (row / 8))) != pos)
            throw std::runtime_error("stock SA sample disagrees with LF cycle");
        if (!pos) break;
        const uint8_t *tile = tiles + 64 * (row / 64);
        const unsigned a = text.data()[pos - 1];
        const unsigned shift = 63 - unsigned(row % 64);
        if (a > 3 || !(load64(tile + 8 * (4 + a)) & (uint64_t(1) << shift)))
            throw std::runtime_error("indexed text disagrees with BWT");
        const uint64_t mask = (~uint64_t(1)) << shift;
        row = first[a] + load64(tile + 8 * a) + __builtin_popcountll(load64(tile + 8 * (4 + a)) & mask);
    }
    const auto after_lf = std::chrono::steady_clock::now();

    // Kasai's previous-neighbor LCP in text order; clipping preserves its
    // minus-one carry. Contribute the length to both adjacent suffixes.
    std::vector<uint8_t> repeat(n);
    uint32_t known = 0;
    for (uint32_t pos = 0; pos < n - 1; ++pos) {
        const uint32_t neighbor = sa[rank[pos] - 1];
        known = lcp(text.data(), n - 1, pos, neighbor, known);
        repeat[pos] = std::max<unsigned>(repeat[pos], known);
        repeat[neighbor] = std::max<unsigned>(repeat[neighbor], known);
        if (known) --known;
    }

    std::vector<uint64_t> marks(words(n));
    std::vector<uint8_t> directory(samples(n));
    for (uint64_t pos = 0; pos < n; ++pos) {
        const uint64_t bit = 2 * pos + repeat[pos];
        if (pos + repeat[pos] >= n || (pos && repeat[pos - 1] > repeat[pos] + 1))
            throw std::runtime_error("invalid repeated-prefix monotonicity");
        marks[bit / 64] |= uint64_t(1) << (bit % 64);
        if (pos % step == 0) directory[pos / step] = repeat[pos];
    }
    const uint64_t mark_bytes = marks.size() * sizeof(marks[0]);
    uLong crc = crc32_z(0, reinterpret_cast<const Bytef *>(marks.data()), mark_bytes);
    crc = crc32_z(crc, directory.data(), directory.size());
    Header h{};
    memcpy(h.format, magic, sizeof(h.format));
    h.format_version = identity_version;   // the 120-byte identity-only layout written below
    h.endian = 0x0807060504030201ULL;
    h.rows = n;
    h.sentinel = sentinel;
    h.max_length = cap;
    h.sample_step = step;
    h.index = IndexIdentity::from(identity);
    h.payload_crc = crc;

    // Exclusive creation protects existing outputs and input index paths.
    FILE *out = fopen(output, "wbx");
    if (!out) throw std::runtime_error("cannot create sidecar exclusively");
    bool ok = fwrite(&h, sizeof(h), 1, out) == 1 &&
              fwrite(marks.data(), sizeof(marks[0]), marks.size(), out) == marks.size() &&
              fwrite(directory.data(), 1, directory.size(), out) == directory.size();
    if (fclose(out) || !ok) {
        unlink(output);
        throw std::runtime_error("cannot write sidecar");
    }

    const auto built = std::chrono::steady_clock::now();
    if (verify) {
        // Independently compare both neighbors without the Kasai carry, and
        // exercise both random select and rolling backward decode at all rows.
        Annotation annotation;
        if (!annotation.load(output, n, sentinel, identity))
            throw std::runtime_error("cannot reopen sidecar");
        uint64_t bit = annotation.seek(n - 1);
        for (uint64_t pos = n; pos-- > 0;) {
            uint64_t r = rank[pos];
            uint32_t before = r == 0 ? 0 : lcp(text.data(), n - 1, pos, sa[r - 1], 0);
            uint32_t after = r + 1 == n ? 0 : lcp(text.data(), n - 1, pos, sa[r + 1], 0);
            int expected = std::max(before, after);
            if (annotation.value(pos, bit) != expected || annotation.seek(pos) != bit)
                throw std::runtime_error("repeat-prefix decoder disagrees with direct LCP");
            if (pos) bit = annotation.previous(bit);
        }
    }
    printf("rows=%lu bytes=%lu bits_per_row=%.6f lf_s=%.4f build_s=%.4f verify=%d\n",
           n, sizeof(h) + mark_bytes + directory.size(),
           (sizeof(h) + mark_bytes + directory.size()) * 8.0 / n,
           std::chrono::duration<double>(after_lf - start).count(),
           std::chrono::duration<double>(built - start).count(), verify);
}

int main(int argc, char **argv)
{
    if (argc < 3 || argc > 4 || (argc == 4 && strcmp(argv[3], "--verify"))) {
        fprintf(stderr, "usage: %s index-prefix sidecar [--verify]\n", argv[0]);
        return 2;
    }
    try {
        build(argv[1], argv[2], argc == 4);
    } catch (const std::exception &e) {
        fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
