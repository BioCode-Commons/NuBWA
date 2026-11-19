#ifndef BWA_MECH_SCRATCH_H
#define BWA_MECH_SCRATCH_H
#include <cstring>
#include <algorithm>
#include <limits>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <mm_malloc.h>

static inline size_t mech_add(size_t a, size_t b) {
    if (b > std::numeric_limits<size_t>::max() - a) {
        fprintf(stderr, "Worker scratch size overflow\n"); exit(EXIT_FAILURE);
    }
    return a + b;
}
static inline size_t mech_mul(size_t a, size_t b) {
    if (a && b > std::numeric_limits<size_t>::max() / a) {
        fprintf(stderr, "Worker scratch size overflow\n"); exit(EXIT_FAILURE);
    }
    return a * b;
}
struct mech_buffer {
    void *data = nullptr;
    size_t capacity = 0;
    mech_buffer() = default;
    mech_buffer(const mech_buffer &) = delete;
    mech_buffer &operator=(const mech_buffer &) = delete;
    bool try_reserve(size_t bytes, size_t preserve = 0) {
        if (bytes > capacity) {
            size_t grown = capacity ? capacity : 64;
            while (grown < bytes) {
                if (grown > std::numeric_limits<size_t>::max() / 2) {
                    grown = bytes;
                    break;
                }
                grown *= 2;
            }
            void *next = _mm_malloc(grown, 64);
            if (!next) return false;
            if (data) {
                if (preserve) memcpy(next, data, std::min(preserve, capacity));
                _mm_free(data);
            }
            data = next; capacity = grown;
        }
        return true;
    }
    void *reserve(size_t bytes, size_t preserve = 0) {
        if (!try_reserve(bytes, preserve)) {
            fprintf(stderr, "Worker scratch allocation failed\n"); exit(EXIT_FAILURE);
        }
        return data;
    }
    void *reserve_elements(size_t count, size_t width, size_t preserve = 0) {
        return reserve(mech_mul(count, width), mech_mul(preserve, width));
    }
    ~mech_buffer() { if (data) _mm_free(data); }
};
struct alignas(64) mech_scratch {
    mech_buffer sa, sorted, sort_one;
};
#endif
