inline __mmask64 diagonal_mask(int n)
{
    return n >= 64 ? ~uint64_t{0} : (uint64_t{1} << n) - 1;
}

inline bool shifted_differs(const uint8_t *ref, const uint8_t *query, int len)
{
    for (int i = 0; i < len; i += 64) {
        const auto present = diagonal_mask(len - i);
        const auto r = _mm512_maskz_loadu_epi8(present, ref + i);
        const auto q = _mm512_maskz_loadu_epi8(present, query + i);
        if (_mm512_cmpneq_epi8_mask(r, q)) return true;
    }
    return false;
}

bool excludes_one_gap(const uint8_t *ref, const uint8_t *query, int ref_len, int query_len,
                      int first, int second)
{
    // All possible starts follow a loss-free prefix. Earlier starts extend
    // the same shifted interval and can only increase its loss.
    const int row = second + 1;
    const auto *r = ref + first;
    const auto *q = query + first;
    // A canonical shifted mismatch costs five, above either row or terminal
    // budget. The row intervals for target shifts one and two are contained
    // in the terminal intervals and use only canonical bytes.
    if (!shifted_differs(r + 1, q, row - 1 - first) ||
        !shifted_differs(r + 2, q, row - 2 - first))
        return false;
    for (int k = 1; k <= 4; ++k) {
        const int terminal = query_len - k;
        if (row > terminal && k > 2) break;
        const int end = std::min(row, terminal);
        if (end <= first || !shifted_differs(r, q + k, end - first)) return false;
    }
    // Target shifts three and four are only reachable at the terminal.
    // Their budgets are at most one, so an ambiguity is also sufficient.
    const int tail = ref_len - query_len;
    if (tail >= 3 && !shifted_differs(r + 3, q, query_len - first)) return false;
    if (tail >= 4 && !shifted_differs(r + 4, q, query_len - first)) return false;
    if (tail > 0) {
        const auto bytes = _mm512_maskz_loadu_epi8(diagonal_mask(std::min(tail, 7)), ref + query_len);
        if (_mm512_cmpgt_epu8_mask(bytes, _mm512_set1_epi8(4))) return false;
    }
    return true;
}

struct DiagonalScore {
    int score;
    int column;
    int terminal;
};

__attribute__((target("popcnt")))
bool certify_diagonal_extended(const uint8_t *ref, const uint8_t *query, int ref_len, int query_len,
                               int seed, DiagonalScore &result)
{
    const __m512i ambiguity = _mm512_set1_epi8(4);
    int deficit = 0, best_score = seed, best_column = 0;
    int first = -1, second = -1;
    for (int offset = 0; offset < query_len; offset += 64) {
        const auto present = diagonal_mask(query_len - offset);
        const auto r = _mm512_maskz_loadu_epi8(present, ref + offset);
        const auto q = _mm512_maskz_loadu_epi8(present, query + offset);
        const uint64_t ambiguous = _mm512_cmpeq_epi8_mask(r, ambiguity) | _mm512_cmpeq_epi8_mask(q, ambiguity);
        const uint64_t unequal = _mm512_cmpneq_epi8_mask(r, q) & ~ambiguous;
        uint64_t losses = ambiguous | unequal;
        const int added = 2 * __builtin_popcountll(ambiguous) + 5 * __builtin_popcountll(unequal);
        if (deficit + added > 10 || _mm512_cmpgt_epu8_mask(r, ambiguity) || _mm512_cmpgt_epu8_mask(q, ambiguity))
            return false;
        while (losses) {
            const int lane = __builtin_ctzll(losses);
            const int column = offset + lane;
            const int score = seed + column - deficit;
            if (score > best_score) {
                best_score = score;
                best_column = column;
            }
            deficit += ambiguous & (uint64_t{1} << lane) ? 2 : 5;
            if (deficit == 5) first = column;
            if (deficit == 10) second = column;
            losses &= losses - 1;
        }
    }
    // Loss ten with a five-loss prefix implies exactly two mismatches and
    // no ambiguity on the diagonal. All larger losses use the native route.
    if (deficit > 6 && (seed <= 10 || first < 0 || second < 0 ||
                        !excludes_one_gap(ref, query, ref_len, query_len, first, second)))
        return false;
    const int final = seed + query_len - deficit;
    if (final > best_score) {
        best_score = final;
        best_column = query_len;
    }
    result = {best_score, best_column, final};
    return true;
}
