#include "mech_scratch.h"
#include <sys/wait.h>
#include <limits>
#include <cstdint>
#include <unistd.h>

int main() {
    mech_buffer sorted, sa;
    // Model large chains in a block, then a small final block with persistent
    // worker capacity. Each jump exceeds twice the initial allocation.
    for (size_t initial : {size_t(8), size_t(64), size_t(2)}) {
        sorted.reserve_elements(initial, sizeof(uint32_t));
        size_t used = 0;
        for (size_t chain : {size_t(3), size_t(4097), size_t(17001)}) {
            auto *p = (uint32_t *)sorted.reserve_elements(
                mech_add(used, chain), sizeof(uint32_t), used);
            if (sorted.capacity < (used + chain) * sizeof(uint32_t)) return 1;
            for (size_t i = 0; i < used; ++i) if (p[i] != i + 1) return 2;
            for (size_t i = 0; i < chain; ++i) p[used + i] = used + i + 1;
            used += chain;
        }
        for (size_t smems : {size_t(6000), size_t(40001), size_t(1)}) {
            size_t count = mech_mul(smems, 5);
            auto *p = (int64_t *)sa.reserve_elements(count, sizeof(int64_t));
            if (sa.capacity < count * sizeof(int64_t)) return 3;
            for (size_t i = 0; i < count; ++i) p[i] = i;
        }
    }
    for (int op : {0, 1}) {
        pid_t child = fork();
        if (!child) {
            volatile size_t result = op ? mech_mul(std::numeric_limits<size_t>::max(), 2)
                                       : mech_add(std::numeric_limits<size_t>::max(), 1);
            (void)result; _exit(0);
        }
        int status;
        if (child < 0 || waitpid(child, &status, 0) < 0 || !WIFEXITED(status) ||
            WEXITSTATUS(status) != EXIT_FAILURE) return 4;
    }
    puts("PASS: multi-doubling growth, preserved seeds, small final block, checked arithmetic");
}
