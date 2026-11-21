// This header follows the original 64-lane byte column functions.
struct Bsw8FreshRow : Bsw8Row {
    __m512i first, last;
};

struct Bsw8QueryEnds {
    uint64_t represented[2] = {};
    __mmask64 lanes[128];

    void init(const uint8_t *lengths, __m512i qlen)
    {
        uint64_t pending = UINT64_MAX;
        while (pending) {
            const unsigned q = lengths[__builtin_ctzll(pending)];
            const auto mask = _mm512_cmpeq_epi8_mask(qlen, _mm512_set1_epi8(q));
            lanes[q] = mask;
            represented[q / 64] |= uint64_t{1} << (q % 64);
            pending &= ~mask;
        }
    }

    void update(Bsw8Row &row, const int8_t *h, int beg, int end) const
    {
        if (beg >= end) return;
        for (int word = beg / 64; word <= end / 64; ++word) {
            uint64_t pending = represented[word];
            if (word == beg / 64) pending &= UINT64_C(0xfffffffffffffffe) << (beg % 64);
            if (word == end / 64) pending &= (UINT64_C(2) << (end % 64)) - 1;
            while (pending) {
                const unsigned q = 64 * word + __builtin_ctzll(pending);
                pending &= pending - 1;
                const auto qv = _mm512_set1_epi8(q);
                const auto live = _mm512_mask_cmple_epi8_mask(row.mex0 & lanes[q], qv, row.tail);
#ifdef NATIVE8_AUDIT
                native8_count("query_buckets_considered", 1);
#endif
                if (!live) continue;

                // The next interior store or the terminal store wrote this H.
                const auto value = _mm512_load_si512(h + q * SIMD_WIDTH8);
                const auto ties = _mm512_mask_cmpge_epi8_mask(live, value, row.gscore);
                row.max_ie = _mm512_mask_mov_epi8(row.max_ie, ties, row.i1);
                row.gscore = _mm512_mask_max_epi8(row.gscore, live, row.gscore, value);
#ifdef NATIVE8_AUDIT
                native8_count("query_loads", 1);
#endif
            }
        }
    }
};

// Heads start nonnegative and take signed maxima with bounded row columns.
static inline __attribute__((always_inline)) unsigned bsw8_max_head(__m512i head)
{
    const auto h256 = _mm256_max_epu8(_mm512_castsi512_si256(head), _mm512_extracti64x4_epi64(head, 1));
    auto h128 = _mm_max_epu8(_mm256_castsi256_si128(h256), _mm256_extracti128_si256(h256, 1));
    h128 = _mm_max_epu8(h128, _mm_srli_si128(h128, 8));
    h128 = _mm_max_epu8(h128, _mm_srli_si128(h128, 4));
    h128 = _mm_max_epu8(h128, _mm_srli_si128(h128, 2));
    h128 = _mm_max_epu8(h128, _mm_srli_si128(h128, 1));
    return _mm_cvtsi128_si32(h128) & 255;
}
