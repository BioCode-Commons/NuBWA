// Exercise the tail certificate and compare native paired-half row prefixes.
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <utility>
#include <vector>
#include "bandedSWA.h"

uint64_t prof[10][112];
extern "C" void stock_run(const int *, int, int, SeqPair *, int, uint8_t *, uint8_t *);
extern "C" void new_run(const int *, int, int, SeqPair *, int, uint8_t *, uint8_t *);
extern "C" uint8_t *new_run_tail_buffer(int);
extern "C" uint32_t pair8_tail_test_scan(int, int, int, int, int, int, int, int, int,
                                        const uint8_t *, const uint8_t *);

struct Row {
    int number;
    uint32_t live;
    std::array<int, 5> geometry;
    std::array<int16_t, 8 * 32> fields;
    std::vector<uint8_t> h, f;
};

static bool record;
static std::vector<Row> oracle[2];
static size_t compared[2];

extern "C" void pair8_tail_trace_row(int half, int number, int nc, const int *geometry, uint32_t live,
                                    const int16_t *fields, const uint8_t *h, const uint8_t *f) {
    if (record) {
        Row row{};
        row.number = number;
        row.live = live;
        std::copy_n(geometry, row.geometry.size(), row.geometry.begin());
        std::copy_n(fields, row.fields.size(), row.fields.begin());
        for (int col = 0; col <= nc; ++col) {
            row.h.insert(row.h.end(), h + 64 * col + 32 * half, h + 64 * col + 32 * (half + 1));
            row.f.insert(row.f.end(), f + 64 * col + 32 * half, f + 64 * col + 32 * (half + 1));
        }
        oracle[half].push_back(std::move(row));
        return;
    }
    if (compared[half] >= oracle[half].size()) {
        std::fprintf(stderr, "Extra native row %d in half %d\n", number, half);
        std::abort();
    }
    const Row &expected = oracle[half][compared[half]++];
    bool equal = expected.number == number && expected.live == live &&
                 std::equal(expected.geometry.begin(), expected.geometry.end(), geometry) &&
                 std::equal(expected.fields.begin(), expected.fields.end(), fields) &&
                 expected.h.size() == size_t(32 * (nc + 1));
    for (int col = 0; equal && col <= nc; ++col) {
        const auto offset = 64 * col + 32 * half;
        equal = std::equal(h + offset, h + offset + 32, expected.h.begin() + 32 * col) &&
                std::equal(f + offset, f + offset + 32, expected.f.begin() + 32 * col);
    }
    if (!equal) {
        std::fprintf(stderr, "Native state differs at row %d in half %d\n", number, half);
        std::abort();
    }
}

struct Batch {
    int count;
    std::vector<SeqPair> lanes;
    std::vector<uint8_t> ref, query;

    explicit Batch(int count) : count(count), lanes(count + 256) {}

    void add(int lane, int nr, int nc, int seed, bool divergent) {
        SeqPair &p = lanes[lane];
        p.id = lane;
        p.idr = ref.size();
        p.idq = query.size();
        p.len1 = nr;
        p.len2 = nc;
        p.h0 = seed;
        for (int j = 0; j < nc; ++j) query.push_back((j + lane) % 4);
        for (int i = 0; i < nr; ++i) {
            const int base = (i + lane) % 4;
            ref.push_back(i >= nc || (divergent && i % 9 == 5) ? (base + 1) % 4 : base);
        }
    }
};

static auto results(const SeqPair &p) {
    return std::array{p.score, p.tle, p.qle, p.gscore, p.gtle, p.max_off};
}

static SeqPair check(const char *label, Batch &batch, const int *params, int band, int shorter_half = -1) {
    auto a = batch.lanes;
    auto b = batch.lanes;
    for (int half = 0; half < 2; ++half) {
        oracle[half].clear();
        compared[half] = 0;
    }
    record = true;
    stock_run(params, 16, band, a.data(), batch.count, batch.ref.data(), batch.query.data());
    record = false;
    new_run(params, 16, band, b.data(), batch.count, batch.ref.data(), batch.query.data());
    for (int i = 0; i < batch.count; ++i) {
        if (results(a[i]) != results(b[i])) {
            std::fprintf(stderr, "%s differs at lane %d\n", label, i);
            std::abort();
        }
    }
    if (shorter_half >= 0 && (compared[shorter_half] >= oracle[shorter_half].size() ||
                             compared[shorter_half] >= compared[1 - shorter_half])) {
        std::fprintf(stderr, "%s did not retire the expected half while peer remained active\n", label);
        std::abort();
    }
    std::printf("PASS %s, row prefixes %zu/%zu and %zu/%zu\n", label,
                compared[0], oracle[0].size(), compared[1], oracle[1].size());
    return b[0];
}

static void certificate_edges() {
    alignas(64) std::array<uint8_t, 64 * 40> h{}, f{};
    const auto scan = [&](int q, int r, int mlen, int band, int end, int best, int gs, int seed) {
        return pair8_tail_test_scan(q, r, mlen, band, end, best, gs, seed, 8, h.data(), f.data()) != 0;
    };
    const auto expect = [](bool pass, const char *label) {
        if (!pass) {
            std::fprintf(stderr, "Certificate edge failed: %s\n", label);
            std::abort();
        }
        std::printf("PASS certificate %s\n", label);
    };
    h[64 * 11] = 11;
    expect(!scan(12, 16, 16, 8, 12, 12, 12, 5), "late equal gscore remains eligible for gtle");
    expect(scan(12, 10, 10, 8, 8, 12, 11, 5), "best equality permits sealing when query end is unreachable");
    expect(!scan(12, 16, 16, 8, 2, 12, 12, 5), "positive stale H outside latest active end");
    expect(scan(12, 10, 10, 8, 9, 12, 12, 5), "shared horizon ends one column before query end");
    expect(!scan(12, 10, 10, 8, 10, 12, 12, 5), "shared horizon exactly reaches query end");
    h[64 * 11] = 0;
    f[64 * 11] = 12;
    expect(!scan(12, 16, 16, 8, 2, 12, 12, 5), "positive stale F beside zero H");
    f[64 * 11] = 1;
    expect(!scan(12, 16, 16, 8, 12, 1, 1, 1), "positive F of one survives the adjusted base test");
    f[64 * 11] = 0;
    expect(!scan(31, 40, 40, 16, 31, 20, 20, 20), "remaining vertical anchor without visible H or F");
}

static void native_late_endpoint(const int *params) {
    Batch batch(64);
    const char ref[] = "13032002012";
    const char query[] = "1313020";
    for (char base : ref) if (base) batch.ref.push_back(base - '0');
    for (char base : query) if (base) batch.query.push_back(base - '0');
    batch.ref.resize(batch.ref.size() + 4096);
    batch.query.resize(batch.query.size() + 4096);
    for (int i = 0; i < batch.count; ++i) {
        batch.lanes[i].id = i;
        batch.lanes[i].len1 = 11;
        batch.lanes[i].len2 = 7;
        batch.lanes[i].h0 = 53;
    }
    const SeqPair final = check("native late equal endpoint", batch, params, 100);
    const Row &row = oracle[0].at(7);
    alignas(64) std::array<uint8_t, 64 * 8> h{}, f{};
    for (int col = 0; col < 8; ++col) {
        std::copy_n(row.h.data() + 32 * col, 32, h.data() + 64 * col);
        std::copy_n(row.f.data() + 32 * col, 32, f.data() + 64 * col);
    }
    const auto scans = [&](int gs) {
        return pair8_tail_test_scan(7, 11, 11, 7, row.geometry[3], row.fields[2 * 32],
                                    gs, 53, 8, h.data(), f.data());
    };
    if (row.number != 8 || row.fields[7 * 32] != 47 || row.fields[5 * 32] != 6 ||
        final.gscore != 47 || final.gtle != 9 || scans(47) || !scans(48)) {
        std::fputs("Native late endpoint no longer exercises the strict gscore bound\n", stderr);
        std::abort();
    }
    std::puts("PASS row 8 gscore 47 / gtle 6 must remain live for the equal gscore at row 9");
}

static void dirty_buffers(const int *params) {
    constexpr int row_bytes = 64;
    constexpr int slot_bytes = row_bytes * MAX_SEQ_LEN16;
    constexpr uint8_t poison = 0xa5;
    Batch batch(64);
    for (int i = 0; i < batch.count; ++i)
        batch.add(i, i < 32 ? 80 : 106, i < 32 ? 16 : 90, 30, false);
    batch.ref.resize(batch.ref.size() + 4096);
    batch.query.resize(batch.query.size() + 4096);
    new_run(params, 16, 16, batch.lanes.data(), 0, batch.ref.data(), batch.query.data());
    for (int slot = 0; slot < 5; ++slot) std::memset(new_run_tail_buffer(slot), poison, slot_bytes);

    check("retirement in poisoned production SoA", batch, params, 16, 0);
    const int used_rows[] = {107, 107 + 3 * 91, 0, 0, 0};
    for (int slot = 0; slot < 5; ++slot) {
        const uint8_t *buffer = new_run_tail_buffer(slot);
        if (!std::all_of(buffer + row_bytes * used_rows[slot], buffer + slot_bytes,
                         [](uint8_t byte) { return byte == poison; })) {
            std::fprintf(stderr, "Production scratch canary changed outside slot %d's active region\n", slot);
            std::abort();
        }
    }
    std::puts("PASS out-of-region SoA and legacy DP canaries");

    Batch fallback(35);
    for (int i = 0; i < fallback.count; ++i) fallback.add(i, 324, 255, 37, true);
    fallback.ref.resize(fallback.ref.size() + 4096);
    fallback.query.resize(fallback.query.size() + 4096);
    check("fallback reads dirty SoA after certified retirement", fallback, params, 100);
    check("wider retry after paired retirement and fallback", batch, params, 100);
}

int main() {
    certificate_edges();
    const int params[] = {6, 1, 6, 1, 100, 5, 1, 4};
    native_late_endpoint(params);
    dirty_buffers(params);
    for (int short_half = 0; short_half < 2; ++short_half) {
        Batch batch(97);
        for (int i = 0; i < batch.count; ++i) {
            const bool is_short = i / 32 == short_half;
            batch.add(i, is_short ? 70 : 106, is_short ? 16 : 90, 30, false);
        }
        batch.ref.resize(batch.ref.size() + 4096);
        batch.query.resize(batch.query.size() + 4096);
        check(short_half ? "upper half retires first" : "lower half retires first", batch, params, 16, short_half);
        check("wider retry and odd tail reuse dirty buffers", batch, params, 100);
    }
    const int alternate[] = {12, 2, 12, 2, 100, 5, 2, 8};
    Batch nondefault(64);
    for (int i = 0; i < nondefault.count; ++i) nondefault.add(i, 70, 46, 37, true);
    nondefault.ref.resize(nondefault.ref.size() + 4096);
    nondefault.query.resize(nondefault.query.size() + 4096);
    check("nondefault scoring leaves the paired recurrence intact", nondefault, alternate, 100);
    if (compared[0] != oracle[0].size() || compared[1] != oracle[1].size()) std::abort();
}
