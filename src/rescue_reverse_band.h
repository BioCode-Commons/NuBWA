// Included after the ordinary signed four-row AVX-512BW recurrence macros.
#include <algorithm>
#include <array>
#include <memory>
#include <vector>

namespace {

struct ReverseEndpoint {
    int16_t target;
    uint8_t query;
};

struct ReverseBandGroup {
    int lanes = 0;
    int rows = 0, cols = 0, qmax = 0, tmax = 0, min_score = 250, radius = 0;
    alignas(64) uint8_t scores[64]{};
    alignas(64) uint8_t qlength[64]{};
    alignas(64) int16_t tlength[64]{};
};

static bool reverse_symbols_supported(const uint8_t *seq, int length)
{
    const __m512i four = _mm512_set1_epi8(4);
    for (int i = 0; i < length; i += 64) {
        const uint64_t lanes = kswv_soa::lowmask(length - i);
        const __m512i value = _mm512_maskz_loadu_epi8(lanes, seq + i);
        if (_mm512_cmpgt_epu8_mask(value, four)) return false;
    }
    return true;
}

static bool reverse_extent(int offset, int length, size_t capacity)
{
    return offset >= 0 && length >= 0 && size_t(offset) <= capacity &&
           size_t(length) <= capacity - size_t(offset);
}

static bool reverse_disjoint(const void *one, size_t size_one, const void *two, size_t size_two)
{
    const uintptr_t a = reinterpret_cast<uintptr_t>(one);
    const uintptr_t b = reinterpret_cast<uintptr_t>(two);
    return a <= b ? b - a >= size_one : a - b >= size_two;
}

static inline int reverse_defect(const SeqPair &pair, const kswr_t *results)
{
    return pair.len2 - results[pair.regid].score;
}

static void reverse_bucket_order(const SeqPair *pairs, int count, const kswr_t *results, SeqPair *ordered)
{
    int next[32]{};
    for (int i = 0; i < count; ++i) ++next[reverse_defect(pairs[i], results) / 8];
    int start = 0;
    for (int &size : next) {
        const int end = start + size;
        size = start;
        start = end;
    }
    for (int i = 0; i < count; ++i)
        ordered[next[reverse_defect(pairs[i], results) / 8]++] = pairs[i];
}

// Physical cells use j=column-1. H/F use actual consumed columns.
static bool reverse_band_group(const ReverseBandGroup &g, const uint8_t *seq1SoA, const uint8_t *seq2SoA,
                               uint8_t *H0, uint8_t *F, uint64_t *colMask8, int mask_stride,
                               ReverseEndpoint *out, uint64_t &cells)
{
    static_assert(KSWV8_NR == 4, "reverse band slab is four rows");
    constexpr bool UseQueryMasks = false;
    const __m512i neg128 = _mm512_set1_epi8(-128);
    const __m512i oe_ins512 = _mm512_set1_epi8(7), e_ins512 = _mm512_set1_epi8(1);
    const __m512i oe_del512 = oe_ins512, e_del512 = e_ins512;
    const __m512i one = _mm512_set1_epi8(1);
    const __m512i no_hit = _mm512_set1_epi8(-1);
    const __m512i five = _mm512_set1_epi8(DUMMY5);
    const __m512i perm512 = _mm512_broadcast_i32x4(
        _mm_setr_epi8(1, -4, -4, -4, -1, -1, -1, -1, -1, -1, -1, -1, -1, 0, 0, 0));
    const __m512i threshold = _mm512_xor_si512(_mm512_load_si512(g.scores), neg128);
    const __m512i query_lengths = _mm512_load_si512(g.qlength);
    const __m512i target_lo = _mm512_load_si512(g.tlength);
    const __m512i target_hi = _mm512_load_si512(g.tlength + 32);
    const uint64_t real = kswv_soa::lowmask(g.lanes);
    uint64_t pending = real;
    uint64_t *colNdm = colMask8;
    uint64_t *colNhi = colMask8 + mask_stride;
    int jfast = 0;
    for (int j = 0; j < g.cols; ++j) {
        const __m512i q = _mm512_load_si512(seq2SoA + 64*j);
        colNdm[j] = ~_mm512_cmpeq_epi8_mask(q, five) | ~real;
        colNhi[j] = ~_mm512_movepi8_mask(q) | ~real;
        if (j == jfast && (colNdm[j] & colNhi[j]) == UINT64_MAX) ++jfast;
    }
    const int a = g.radius, b = a / 2;
    int prev_left = 0, prev_right = 0;
    for (int i = 0; i < g.tmax; i += KSWV8_NR) {
        const int left = std::max(0, i - a) & ~7;
        const int right = std::min(g.cols, (std::min(g.qmax, i + KSWV8_NR + b) + 7) & ~7);
        if (left >= right) return false;
        cells += KSWV8_NR * (right - left);

        // Capture the only entering top diagonal before modifying the planes.
        // New physical columns, including a disjoint next slab, start at floor.
        __m512i h00a = prev_left < left && left <= prev_right
            ? _mm512_load_si512(H0 + 64*left) : neg128;
        for (int c = std::max(left + 1, prev_right + 1); c <= right; ++c) {
            _mm512_store_si512(H0 + 64*c, neg128);
            _mm512_store_si512(F + 64*c, neg128);
        }
        __m512i h00b = neg128, h00c = neg128, h00d = neg128;
        __m512i ea = neg128, eb = neg128, ec = neg128, ed = neg128;
        __m512i imaxa = neg128, imaxb = neg128, imaxc = neg128, imaxd = neg128;
        uint64_t *qma = nullptr, *qmb = nullptr, *qmc = nullptr, *qmd = nullptr;
        uint8_t *Hout = H0, *Fout = F;
        const __m512i s1a = _mm512_load_si512(seq1SoA + 64*i);
        const __m512i s1b = _mm512_load_si512(seq1SoA + 64*(i + 1));
        const __m512i s1c = _mm512_load_si512(seq1SoA + 64*(i + 2));
        const __m512i s1d = _mm512_load_si512(seq1SoA + 64*(i + 3));
        const __mmask64 rowNhiA = ~_mm512_movepi8_mask(s1a);
        const __mmask64 rowNhiB = ~_mm512_movepi8_mask(s1b);
        const __mmask64 rowNhiC = ~_mm512_movepi8_mask(s1c);
        const __mmask64 rowNhiD = ~_mm512_movepi8_mask(s1d);
        const bool full_rows = ((rowNhiA & rowNhiB & rowNhiC & rowNhiD) | ~real) == UINT64_MAX;

        __m512i first_a = no_hit, first_b = no_hit, first_c = no_hit, first_d = no_hit;
        const int start_hit = i + KSWV8_NR < g.min_score ? right :
            std::min(right, std::max(left, g.min_score - 1));
        __m512i coordinate = _mm512_set1_epi8(start_hit);
        const int fast_end = std::min(right, jfast);
        int j = left;

#define REVERSE_BAND_HIT(FIRST, H)                                                 \
    FIRST = _mm512_mask_min_epu8(FIRST, _mm512_mask_cmpeq_epi8_mask(queries, H, threshold), \
                                 FIRST, coordinate);
#define REVERSE_BAND_FIND                                                         \
    const __mmask64 queries = pending & _mm512_cmpgt_epu8_mask(query_lengths, coordinate); \
    REVERSE_BAND_HIT(first_a, ha) REVERSE_BAND_HIT(first_b, hb)                     \
    REVERSE_BAND_HIT(first_c, hc) REVERSE_BAND_HIT(first_d, hd)                     \
    coordinate = _mm512_add_epi8(coordinate, one);
#define REVERSE_BAND_COLUMNS(MODE, END)                                             \
    {                                                                             \
        const int no_hit_end = std::min(END, start_hit);                            \
        for (; j < no_hit_end; ++j) KSWV8G_CELL(1, MODE, 0, 0, seq2SoA, KSWV8G_SAVE) \
        for (; j < END; ++j)                                                       \
            KSWV8G_CELL(1, MODE, 0, 0, seq2SoA, KSWV8G_SAVE REVERSE_BAND_FIND)       \
    }
        if (full_rows) REVERSE_BAND_COLUMNS(0, fast_end)
        else REVERSE_BAND_COLUMNS(1, fast_end)
        REVERSE_BAND_COLUMNS(2, right)
#undef REVERSE_BAND_COLUMNS
#undef REVERSE_BAND_FIND
#undef REVERSE_BAND_HIT

        prev_left = left;
        prev_right = right;
        const __m512i first[] = {first_a, first_b, first_c, first_d};
        for (int row = i; row < std::min(i + KSWV8_NR, g.tmax); ++row) {
            const __m512i at = first[row - i];
            const __m512i r = _mm512_set1_epi16(row);
            const uint64_t valid_target = uint64_t(_mm512_cmpgt_epi16_mask(target_lo, r)) |
                (uint64_t(_mm512_cmpgt_epi16_mask(target_hi, r)) << 32);
            uint64_t found = pending & valid_target & _mm512_cmpneq_epi8_mask(at, no_hit);
            if (!found) continue;
            alignas(64) uint8_t query[64];
            _mm512_store_si512(query, at);
            pending &= ~found;
            while (found) {
                const int lane = __builtin_ctzll(found);
                found &= found - 1;
                out[lane] = {int16_t(row), query[lane]};
            }
            if (!pending) return true;
        }
    }
    return false;
}

} // namespace

ReverseBandResult kswv::getScores8ReverseLinked(SeqPair *pairs, int count,
        const SeqPair *original, int result_count, uint8_t *ref, size_t ref_size,
        uint8_t *query, size_t query_size, kswr_t *results)
{
    if (!count) return {ReverseBandStatus::empty};
    if (count < 0 || count > INT32_MAX - SIMD_WIDTH8 || result_count < 0 || !pairs || !ref || !query || !results)
        return {ReverseBandStatus::invalid_input};
    const int rounded = (count + SIMD_WIDTH8 - 1) / SIMD_WIDTH8 * SIMD_WIDTH8;
    const size_t result_bytes = size_t(result_count) * sizeof(*results);
    const size_t descriptor_bytes = size_t(rounded) * sizeof(*pairs);
    if (!reverse_disjoint(results, result_bytes, ref, ref_size) ||
        !reverse_disjoint(results, result_bytes, query, query_size) ||
        !reverse_disjoint(pairs, descriptor_bytes, ref, ref_size) ||
        !reverse_disjoint(pairs, descriptor_bytes, query, query_size) ||
        !reverse_disjoint(pairs, descriptor_bytes, results, result_bytes))
        return {ReverseBandStatus::invalid_input};
    for (int i = 0; i < count; ++i) {
        const SeqPair &p = pairs[i];
        if (p.regid < 0 || p.regid >= result_count ||
            !reverse_extent(p.idr, p.len1, ref_size) || !reverse_extent(p.idq, p.len2, query_size) ||
            int64_t(p.len1) + KSWV8_NR > maxRefLen || ((int64_t(p.len2) + 15) & ~15) >= maxQerLen)
            return {ReverseBandStatus::invalid_input};
    }
    ReverseBandResult evidence{ReverseBandStatus::applied};
    const auto fallback = [&](ReverseBandStatus status) {
        getScores8(pairs, ref, query, results, count, 1, 1);
        evidence.status = status;
        return evidence;
    };
    if (!fast8 || w_match != 1 || w_mismatch != -4 || w_ambig != -1 ||
        o_del != 6 || o_ins != 6 || e_del != 1 || e_ins != 1 || count > result_count ||
        !original || !reverse_disjoint(ref, ref_size, query, query_size))
        return fallback(ReverseBandStatus::guard_fallback);

    // The producer owns the already-reversed buffers and disjoint result array.
    // Treat malformed but native-callable data as unsupported by this kernel.
    try {
        std::vector<uint8_t> seen(result_count);
        for (int i = 0; i < count; ++i) {
            const SeqPair &p = pairs[i];
            if (seen[p.regid]++)
                return fallback(ReverseBandStatus::guard_fallback);
            const SeqPair &origin = original[p.regid];
            const kswr_t &hit = results[p.regid];
            if (origin.regid != p.regid || origin.id != p.id || origin.idr != p.idr ||
                origin.idq != p.idq || origin.len1 != p.len1 ||
                (origin.h0 & ~0xffff) != (KSW_XBYTE | KSW_XSTART | KSW_XSUBO) ||
                hit.score < (origin.h0 & 0xffff) ||
                p.len1 <= 0 || p.len1 > INT16_MAX ||
                origin.len2 <= 0 || origin.len2 > 249 ||
                hit.te < 0 || hit.te >= p.len1 || hit.qe < 0 || hit.qe >= origin.len2 ||
                hit.score <= 0 || hit.score > p.len2 || hit.score > hit.te + 1 ||
                p.h0 != (KSW_XSTOP | hit.score) || p.len2 != hit.qe + 1 ||
                !reverse_extent(p.idq, origin.len2, query_size) ||
                !reverse_symbols_supported(query + p.idq, origin.len2) ||
                !reverse_symbols_supported(ref + p.idr, hit.te + 1))
                return fallback(ReverseBandStatus::guard_fallback);
        }

        std::vector<SeqPair> work(rounded);
        reverse_bucket_order(pairs, count, results, work.data());

        // Keep candidate endpoint changes private until every group has hit.
        std::vector<ReverseEndpoint> endpoints(count);
        for (int first = 0; first < count; first += SIMD_WIDTH8) {
            ReverseBandGroup group;
            group.lanes = std::min(count - first, SIMD_WIDTH8);
            const uint8_t *ref_sources[SIMD_WIDTH8]{}, *query_sources[SIMD_WIDTH8]{};
            int32_t ref_lengths[SIMD_WIDTH8]{}, query_lengths[SIMD_WIDTH8]{}, quanta[SIMD_WIDTH8]{};
            for (int lane = 0; lane < group.lanes; ++lane) {
                const SeqPair &p = work[first + lane];
                const kswr_t &hit = results[p.regid];
                ref_sources[lane] = ref + p.idr;
                query_sources[lane] = query + p.idq;
                ref_lengths[lane] = p.len1;
                query_lengths[lane] = p.len2;
                quanta[lane] = (p.len2 + 15) & ~15;
                group.rows = std::max(group.rows, p.len1);
                group.cols = std::max(group.cols, quanta[lane]);
                group.qmax = std::max(group.qmax, p.len2);
                group.tmax = std::max(group.tmax, hit.te + 1);
                group.radius = std::max(group.radius, p.len2 - hit.score - 6);
                group.min_score = std::min(group.min_score, hit.score);
                group.scores[lane] = hit.score;
                group.qlength[lane] = p.len2;
                group.tlength[lane] = hit.te + 1;
            }
            kswv_soa::fill64(soa1, group.rows + KSWV8_NR, ref_sources, ref_lengths, nullptr, 0, 0);
            kswv_soa::fill64(soa2, group.cols + 1, query_sources, query_lengths, quanta, 1, AMBQ);
            ++evidence.packed_groups;
            if (!reverse_band_group(group, soa1, soa2, H8_0, F8, colMask8, maxQerLen,
                                    endpoints.data() + first, evidence.vector_cells))
                return fallback(ReverseBandStatus::stop_fallback);
        }
        for (int i = 0; i < count; ++i) {
            kswr_t &hit = results[work[i].regid];
            hit.tb = hit.te - endpoints[i].target;
            hit.qb = hit.qe - endpoints[i].query;
        }
    } catch (const std::bad_alloc &) {
        return fallback(ReverseBandStatus::guard_fallback);
    }
    return evidence;
}
