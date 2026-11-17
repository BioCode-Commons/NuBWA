#ifndef BWA_MECH_SCRATCH_H
#define BWA_MECH_SCRATCH_H
#include <cstring>
#include <algorithm>
#include "bandedSWA.h"
#include "kswv.h"

struct mech_buffer {
    void *data = nullptr;
    size_t capacity = 0;
    mech_buffer() = default;
    mech_buffer(const mech_buffer &) = delete;
    mech_buffer &operator=(const mech_buffer &) = delete;
    void *reserve(size_t bytes, size_t preserve = 0) {
        if (bytes > capacity) {
            void *next = _mm_malloc(bytes, 64);
            if (!next) { fprintf(stderr, "Worker scratch allocation failed\n"); exit(EXIT_FAILURE); }
            if (data) {
                if (preserve) memcpy(next, data, std::min(preserve, capacity));
                _mm_free(data);
            }
            data = next; capacity = bytes;
        }
        return data;
    }
    ~mech_buffer() { _mm_free(data); }
};
struct alignas(64) mech_scratch {
    mech_buffer sa, sorted, sort_one;
    BandedPairWiseSW *left = nullptr, *right = nullptr;
    kswv *mate = nullptr;
    int mate_ref = 0, mate_query = 0;
    ~mech_scratch() { delete left; delete right; delete mate; }
};
#endif
