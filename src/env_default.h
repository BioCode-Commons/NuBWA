#ifndef NUBWA_ENV_DEFAULT_H
#define NUBWA_ENV_DEFAULT_H

#include <cstdlib>
#include <cstring>

// Every NuBWA optimization is on by default and gives the same output as the stock code it replaces. Its
// environment variable turns it off when set to 0, to narrow down a problem or to compare a path with the
// stock code in the tests; any other value, or no value, keeps the default.
inline bool env_default_on(const char *name)
{
    const char *value = std::getenv(name);
    return !(value && std::strcmp(value, "0") == 0);
}

#endif
