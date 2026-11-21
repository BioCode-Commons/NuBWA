template <int SUB, bool OCCUPANCY, bool GATHER>
static inline __attribute__((always_inline))
void bsw8_fresh_row(Bsw8FreshRow &row, int8_t *h, int8_t *f, const uint8_t *query,
                    int beg, int jg, int end, int trim_end)
{
    if (beg >= end) return;
    if constexpr (GATHER) {
        if (trim_end > beg)
            bsw8_fresh_cols<SUB, false, OCCUPANCY, true>(row, h, f, query, beg, trim_end);
        bsw8_fresh_cols<SUB, false, OCCUPANCY, false>(row, h, f, query, trim_end, end);
    } else {
        const int split = trim_end < jg ? trim_end : jg;
        if (split > beg)
            bsw8_fresh_cols<SUB, false, OCCUPANCY, true>(row, h, f, query, beg, split);
        if (jg > split)
            bsw8_fresh_cols<SUB, false, OCCUPANCY, false>(row, h, f, query, split, jg);
        if (trim_end > jg)
            bsw8_fresh_cols<SUB, true, OCCUPANCY, true>(row, h, f, query, jg, trim_end);
        const int gs_begin = trim_end > jg ? trim_end : jg;
        bsw8_fresh_cols<SUB, true, OCCUPANCY, false>(row, h, f, query, gs_begin, end);
    }
}
