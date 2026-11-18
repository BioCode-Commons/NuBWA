// Counter blocks must aggregate (including max) before each OS thread exits.
#define P5_COUNTERS 1
#include "p5_counters.h"
#include <thread>
#include <cassert>
int main()
{
    for (unsigned i = 1; i <= 1000; ++i) {
        std::thread t([i]() { P5C_ADD(P5C_PAIRS, i); P5C_ADD(P5C_DEDUP_NMAX, i); });
        t.join();
        assert(p5c_total().v[P5C_PAIRS] == i * (i + 1) / 2);
        assert(p5c_total().v[P5C_DEDUP_NMAX] == i);
    }
    puts("counters_lifetime_test OK (1000 recreated threads)");
}
