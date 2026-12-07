#ifndef BWA_BSW_BUFFER_H
#define BWA_BSW_BUFFER_H

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <mm_malloc.h>
#include "macro.h"

[[noreturn]] static inline void bsw_buffer_error()
{
    std::fprintf(stderr, "Alignment sequence buffer size or allocation failed\n");
    std::exit(EXIT_FAILURE);
}

// SeqPair stores sequence offsets and lengths as signed 32-bit integers.
static inline int64_t bsw_buffer_end(int64_t offset, int64_t length)
{
    if (offset < 0 || length < 0 || offset > INT32_MAX || length > INT32_MAX - offset)
        bsw_buffer_error();
    return offset + length;
}

static inline void bsw_grow_buffers(uint8_t *&left, uint8_t *&right,
                                    int64_t &capacity, int64_t end)
{
    const uint64_t limit = std::numeric_limits<size_t>::max() - MAX_LINE_LEN;
    if (capacity < 0 || end < 0 || end > INT32_MAX || uint64_t(capacity) > limit)
        bsw_buffer_error();
    if (end < capacity) return;
    int64_t grown = capacity ? capacity : 64;
    while (grown <= end) grown *= 2;
    if (uint64_t(grown) > limit) bsw_buffer_error();
    const size_t bytes = size_t(grown) + MAX_LINE_LEN;
    uint8_t *new_left = (uint8_t *)_mm_malloc(bytes, 64);
    uint8_t *new_right = (uint8_t *)_mm_malloc(bytes, 64);
    if (!new_left || !new_right) bsw_buffer_error();
    if (left) std::memcpy(new_left, left, size_t(capacity) + MAX_LINE_LEN);
    if (right) std::memcpy(new_right, right, size_t(capacity) + MAX_LINE_LEN);
    _mm_free(left); _mm_free(right);
    left = new_left; right = new_right; capacity = grown;
}

#endif
