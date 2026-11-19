#include "bsw_buffer.h"
#include <cassert>
#include <initializer_list>
#include <sys/wait.h>
#include <unistd.h>
#include <cerrno>

static int fail_allocation, allocations;
extern "C" int __real_posix_memalign(void **, size_t, size_t);
extern "C" int __wrap_posix_memalign(void **p, size_t alignment, size_t bytes)
{
    if (fail_allocation && ++allocations == fail_allocation) return ENOMEM;
    return __real_posix_memalign(p, alignment, bytes);
}

int main()
{
    uint8_t *left = nullptr, *right = nullptr;
    int64_t capacity = 0;
    bsw_grow_buffers(left, right, capacity, 1);
    for (int64_t end : {int64_t(17), int64_t(64), int64_t(4097), int64_t(17001), int64_t(1)}) {
        const int64_t old = capacity;
        for (int64_t i = 0; i < old + MAX_LINE_LEN; ++i) {
            left[i] = uint8_t(i); right[i] = uint8_t(i ^ 0x5a);
        }
        auto *prev_left = left, *prev_right = right;
        bsw_grow_buffers(left, right, capacity, end);
        assert(capacity > end && uintptr_t(left) % 64 == 0 && uintptr_t(right) % 64 == 0);
        if (end < old) assert(left == prev_left && right == prev_right && capacity == old);
        for (int64_t i = 0; i < old + MAX_LINE_LEN; ++i) {
            assert(left[i] == uint8_t(i)); assert(right[i] == uint8_t(i ^ 0x5a));
        }
        left[capacity + MAX_LINE_LEN - 1] = 1;
        right[capacity + MAX_LINE_LEN - 1] = 2;
    }
    assert(bsw_buffer_end(INT32_MAX - 1, 1) == INT32_MAX);
    for (int mode = 0; mode < 6; ++mode) {
        pid_t child = fork(); assert(child >= 0);
        if (!child) {
            if (mode == 0) bsw_buffer_end(INT32_MAX, 1);
            if (mode == 1) bsw_buffer_end(0, -1);
            if (mode == 2) bsw_grow_buffers(left, right, capacity, INT64_MAX);
            if (mode == 3) { int64_t invalid = -1; bsw_grow_buffers(left, right, invalid, 1); }
            if (mode >= 4) {
                fail_allocation = mode - 3; allocations = 0;
                bsw_grow_buffers(left, right, capacity, 1 << 20);
            }
            _exit(0);
        }
        int status; assert(waitpid(child, &status, 0) == child);
        assert(WIFEXITED(status) && WEXITSTATUS(status) == EXIT_FAILURE);
    }
    _mm_free(left); _mm_free(right);
    std::puts("PASS: alignment buffer growth, both-side preservation, padding, reuse, checked extents and either allocation failure");
}
