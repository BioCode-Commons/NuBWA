// Differential tests through the ordinary AVX-512BW getScores16 entry point.
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#define private public   // Inspect the production SoA and DP slots.
#include "bandedSWA.h"
#undef private

uint64_t prof[10][112];
extern "C" void stock_run(const int *, int, int, SeqPair *, int, uint8_t *, uint8_t *);
extern "C" void bsw_pair8_test_routes(uint64_t *);
extern "C" void bsw_pair8_test_trace_record(int);
extern "C" void bsw_pair8_test_trace_start();
extern "C" void bsw_pair8_test_trace_finish();
extern "C" void bsw_pair8_test_trace_totals();

using Params = std::array<int, 8>;
using Routes = std::array<uint64_t, 3>;
constexpr size_t row_bytes = 64;
constexpr size_t slot_bytes = MAX_SEQ_LEN16 * row_bytes;
constexpr uint8_t poison = 0xa5;

struct Batch {
    int count;
    std::vector<SeqPair> lanes;
    std::vector<uint8_t> ref, query;

    explicit Batch(int count) : count(count), lanes(count + 256) {}

    void append(int i, int nr, int nc, int seed, bool ambiguous = false) {
        SeqPair &lane = lanes[i];
        lane.id = i;
        lane.seqid = 2 * i;
        lane.regid = 3 * i;
        lane.idr = ref.size();
        lane.idq = query.size();
        lane.len1 = nr;
        lane.len2 = nc;
        lane.h0 = seed;
        for (int row = 0; row < nr; ++row) ref.push_back(ambiguous && row % 7 == 2 ? 4 : (row + i) % 4);
        for (int col = 0; col < nc; ++col) query.push_back(ambiguous && col % 11 == 3 ? 4 : (col + i) % 4);
    }

    void finish() { ref.resize(ref.size() + 4096); query.resize(query.size() + 4096); }
};

static bool filled(const uint8_t *from, const uint8_t *until) {
    return std::all_of(from, until, [](uint8_t value) { return value == poison; });
}

static auto outputs(const SeqPair &lane) {
    return std::array{lane.score, lane.tle, lane.qle, lane.gscore, lane.gtle, lane.max_off};
}

static auto input(const SeqPair &lane) {
    return std::array{lane.id, lane.seqid, lane.regid, lane.idr, lane.idq, lane.len1, lane.len2, lane.h0};
}

static void check(BandedPairWiseSW &candidate, const Params &params, const char *name, Batch batch,
                  int band, Routes expected, int trace_start, bool check_scratch, bool check255 = false) {
    batch.finish();
    auto exact = batch.lanes;
    stock_run(params.data(), 16, band, exact.data(), batch.count, batch.ref.data(), batch.query.data());
    if (trace_start >= 0) {
        for (int half = 0; half < 2; ++half) {
            std::vector<SeqPair> group(32 + 256);
            std::copy_n(batch.lanes.data() + trace_start + 32 * half, 32, group.data());
            bsw_pair8_test_trace_record(half);
            stock_run(params.data(), 16, band, group.data(), 32, batch.ref.data(), batch.query.data());
        }
        bsw_pair8_test_trace_start();
    }
    if (check_scratch) {
        std::memset(candidate.soa1_, poison, slot_bytes);
        std::memset(candidate.soa2_, poison, slot_bytes);
        std::memset(candidate.F16_, poison, slot_bytes);
        std::memset(candidate.H16_, poison, slot_bytes);
        std::memset(candidate.H16__, poison, slot_bytes);
    }
    Routes before, after;
    bsw_pair8_test_routes(before.data());
    candidate.getScores16(batch.lanes.data(), batch.ref.data(), batch.query.data(), batch.count, 1, band);
    bsw_pair8_test_routes(after.data());
    if (trace_start >= 0) bsw_pair8_test_trace_finish();
    for (size_t k = 0; k < after.size(); ++k) after[k] -= before[k];
    if (after != expected) {
        std::fprintf(stderr, "%s unexpected routes %lu/%lu/%lu\n", name, after[0], after[1], after[2]);
        std::exit(1);
    }
    int nr = 0, nc = 0;
    for (int i = 0; i < batch.count; ++i) {
        if (outputs(batch.lanes[i]) != outputs(exact[i]) || input(batch.lanes[i]) != input(exact[i])) {
            std::fprintf(stderr, "%s differs at lane %d\n", name, i);
            std::exit(1);
        }
        nr = std::max(nr, batch.lanes[i].len1);
        nc = std::max(nc, batch.lanes[i].len2);
    }
    if (check_scratch) {
        const size_t query_rows = nc + 1;
        const size_t used = row_bytes * (nr + 1 + 2 * query_rows + std::max<size_t>(2, query_rows));
        const uint8_t *legacy[] = {reinterpret_cast<uint8_t *>(candidate.F16_),
                                   reinterpret_cast<uint8_t *>(candidate.H16_),
                                   reinterpret_cast<uint8_t *>(candidate.H16__)};
        if (!filled(candidate.soa1_ + row_bytes * (nr + 1), candidate.soa1_ + slot_bytes) ||
            !filled(candidate.soa2_ + used, candidate.soa2_ + slot_bytes) ||
            !filled(legacy[0], legacy[0] + slot_bytes) || !filled(legacy[1], legacy[1] + slot_bytes) ||
            !filled(legacy[2], legacy[2] + slot_bytes)) {
            std::fprintf(stderr, "%s changed scratch outside the assigned regions\n", name);
            std::exit(1);
        }
    }
    if (check255 && batch.lanes[63].score != 255) {
        std::fprintf(stderr, "%s failed to retain score 255\n", name);
        std::exit(1);
    }
    std::printf("PASS %s (paired %lu, capacity rejects %lu, legacy groups %lu)\n",
                name, after[0], after[1], after[2]);
}

static Batch capacity_batch(int rows, int count) {
    Batch batch(count);
    for (int i = 0; i < count; ++i)
        batch.append(i, i == 0 ? rows : i == 32 ? 254 : 3, i == 32 ? 254 : 2, 1, i == 32);
    return batch;
}

int main() {
    const Params standard = {6, 1, 6, 1, 100, 5, 1, 4};
    int8_t matrix[25] = {};
    BandedPairWiseSW candidate(6, 1, 6, 1, 100, 5, matrix, 1, 4, 1);
    candidate.zero_padding_h0 = true;

    Batch sentinel(64);
    for (int i = 0; i < 64; ++i) sentinel.append(i, 1, i < 32 ? 0 : 1, i == 63 ? 254 : 0);
    check(candidate, standard, "H[1], half sentinels and score 255", sentinel, 3, {1, 0, 0}, 0, true, true);
    check(candidate, standard, "second SoA slot exactly full", capacity_batch(32002, 64), 100, {1, 0, 0}, 0, true);
    check(candidate, standard, "capacity reject followed by an original pair", capacity_batch(32003, 96), 100,
          {1, 1, 1}, 32, false);

    Batch retry(97);
    for (int i = 0; i < 97; ++i) retry.append(i, 94 + i % 9, 90 + i % 7, 20, i % 3 == 0);
    check(candidate, standard, "narrow band and unpaired tail", retry, 1, {1, 0, 2}, 0, false);
    check(candidate, standard, "wider retry reuses dirty SoA slots", retry, 100, {1, 0, 2}, 0, false);

    Batch long_query(64), high_seed(64);
    for (int i = 0; i < 64; ++i) {
        long_query.append(i, 20, i == 0 ? 255 : 20, 20);
        high_seed.append(i, 20, 20, i == 63 ? 256 : 20);
    }
    check(candidate, standard, "query length 255 fallback", long_query, 20, {0, 0, 2}, -1, false);
    check(candidate, standard, "score above 255 fallback", high_seed, 20, {0, 0, 2}, -1, false);
    BandedPairWiseSW wrap_boundary(6, 2, 6, 1, 100, 5, matrix, 1, 4, 1);
    Params wrap_params = standard;
    wrap_params[1] = 2;
    check(wrap_boundary, wrap_params, "signed vertical boundary wrap fallback", capacity_batch(17000, 64), 100,
          {0, 0, 2}, -1, false);
    BandedPairWiseSW negative(6, 1, 6, 1, 100, 5, matrix, -1, 4, 1);
    Params neg = standard;
    neg[6] = -1;
    check(negative, neg, "negative match fallback", sentinel, 3, {0, 0, 2}, -1, false);
    bsw_pair8_test_trace_totals();
}
