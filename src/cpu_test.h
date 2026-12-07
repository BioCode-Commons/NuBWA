#pragma once

#include <cstdlib>
#include <cstring>

namespace cpu_test {

// NUBWA_TEST_CPU=cascadelake makes a newer host take the paths of an AVX-512BW CPU without AVX-512 VBMI and
// VPOPCNTDQ (Skylake-SP and Cascade Lake), so the tests cover them on any host.
inline bool no_icelake_extensions()
{
    static const bool set = [] {
        const char *cpu = std::getenv("NUBWA_TEST_CPU");
        return cpu && std::strcmp(cpu, "cascadelake") == 0;
    }();
    return set;
}

} // namespace cpu_test
