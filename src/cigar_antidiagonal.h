#pragma once

#include "ksw.h"

#include <cstdint>
#include <cstring>

namespace cigar_antidiagonal {

inline constexpr int8_t default_matrix[25] = {
     1, -4, -4, -4, -1,
    -4,  1, -4, -4, -1,
    -4, -4,  1, -4, -1,
    -4, -4, -4,  1, -1,
    -1, -1, -1, -1, -1,
};

inline constexpr int max_length = 255;
inline constexpr int max_width = 31;
inline constexpr int vector_lanes = 32;
inline constexpr int trace_padding = vector_lanes - 1;

inline int direction_size(int qlen, int tlen, int width)
{
    return (qlen + tlen - 1) * (width + 1);
}

inline int direction_offset(int i, int j, int width)
{
    return (i + j) * (width + 1) + (j - i + width) / 2;
}

inline bool admitted(bool certified, int qlen, int tlen, int m, const int8_t *mat,
                     int od, int ed, int oi, int ei, int width,
                     const int *n_cigar, uint32_t *const *cigar)
{
    return certified && n_cigar && cigar && width >= 8 && width <= max_width &&
           qlen >= 1 && qlen <= max_length && tlen >= 1 && tlen <= max_length &&
           qlen - tlen <= width && tlen - qlen <= width &&
           m == 5 && od == 6 && ed == 1 && oi == 6 && ei == 1 &&
           std::memcmp(mat, default_matrix, sizeof(default_matrix)) == 0;
}

// The width witness has already checked that each real input byte is in 0..4.
// directions needs direction_size(...) + trace_padding bytes.
int score_directions(int qlen, const uint8_t *query, int tlen, const uint8_t *target,
                     int width, uint8_t *directions, uint8_t padding);
int vector_global2(int qlen, const uint8_t *query, int tlen, const uint8_t *target,
                   int width, int *n_cigar, uint32_t **cigar);

inline int dispatch(bool enabled, bool certified, int qlen, const uint8_t *query,
                    int tlen, const uint8_t *target, int m, const int8_t *mat,
                    int od, int ed, int oi, int ei, int width, int *n_cigar, uint32_t **cigar)
{
    if (enabled && admitted(certified, qlen, tlen, m, mat, od, ed, oi, ei, width, n_cigar, cigar))
        return vector_global2(qlen, query, tlen, target, width, n_cigar, cigar);
    return ksw_global2(qlen, query, tlen, target, m, mat, od, ed, oi, ei, width, n_cigar, cigar);
}

} // namespace cigar_antidiagonal
