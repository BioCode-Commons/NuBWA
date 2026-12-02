#define _GNU_SOURCE
#include <dlfcn.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* Report a delayed close error only on the test's named output. */
int fclose(FILE *stream)
{
    int (*real_close)(FILE *) = dlsym(RTLD_NEXT, "fclose");
    const char *output = getenv("NUBWA_TEST_FAIL_CLOSE");
    char fd_path[64], path[4096];
    snprintf(fd_path, sizeof(fd_path), "/proc/self/fd/%d", fileno(stream));
    const ssize_t count = readlink(fd_path, path, sizeof(path));
    const int inject = output && count > 0 && strlen(output) == (size_t)count &&
        memcmp(path, output, count) == 0;
    const int status = real_close(stream);
    if (!status && inject) {
        errno = EIO;
        return EOF;
    }
    return status;
}
