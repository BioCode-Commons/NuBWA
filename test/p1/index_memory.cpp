#include <sys/mman.h>
#include <cerrno>
static int advice_mode = 0, huge_calls = 0, nohuge_calls = 0;
static int test_madvise(void *p, size_t n, int advice) {
    if (advice == MADV_HUGEPAGE) ++huge_calls;
    else if (advice == MADV_NOHUGEPAGE) ++nohuge_calls;
    if (advice_mode == 1 || (advice_mode == 2 && advice == MADV_NOHUGEPAGE)) {
        errno = EINVAL;
        return -1;
    }
    return madvise(p, n, advice);
}
#define madvise test_madvise
#include "index_memory.h"
#undef madvise
#include <sys/wait.h>
#include <vector>
#include <cstring>

int main(int argc, char **argv)
{
    if (argc != 2) return 2;
    const size_t huge = 2UL << 20;
    for (size_t n : {size_t(1), huge-1, huge, huge+1, 8*huge+1, 8*huge+7}) {
        std::vector<unsigned char> expected(n);
        for (size_t i = 0; i < n; ++i) expected[i] = (i * 17 + 66) % 251;
        FILE *fp = fopen(argv[1], "w+b");
        if (!fp || fwrite(expected.data(), 1, n, fp) != n || fflush(fp)) return 3;
        // Nonzero file offsets exercise mixed buffered stdio / pread handling.
        for (int nt : {1, 2, 8, 16}) {
            rewind(fp);
            void *p = index_malloc(n);
            memset(p, 0xa5, n);
            index_read(fp, p, n, nt);
            if (ftello(fp) != (off_t)n || memcmp(p, expected.data(), n)) return 4;
            if (n > 1) {
                fseeko(fp, 1, SEEK_SET);
                index_read(fp, p, n-1, nt);
                if (ftello(fp) != (off_t)n || memcmp(p, expected.data()+1, n-1)) return 5;
            }
            // Force the fallback deterministically, independent of host THP state.
            free(p);
            p = index_malloc(n); // untouched suffix must fault during the read
            rewind(fp);
            index_read(fp, p, n, nt, 0);
            if (ftello(fp) != (off_t)n || memcmp(p, expected.data(), n)) return 8;
            free(p);
        }
        fclose(fp);
    }
    // Advice unsupported: threshold zero must not activate the guard. Failed
    // fallback advice must still allow all bytes to be read with ordinary pages.
    for (int mode : {1, 2}) {
        setenv("BWAOPT_THP", "1", 1);
        advice_mode = mode; huge_calls = nohuge_calls = 0;
        const size_t n = 8 * huge + 7;
        FILE *fp = fopen(argv[1], "rb");
        void *p = index_malloc(n);
        index_read(fp, p, n, 1, 0);
        if (ftello(fp) != (off_t)n || huge_calls < 1) return 9;
        const unsigned char *data = (const unsigned char *)p;
        for (size_t i = 0; i < n; ++i)
            if (data[i] != (i * 17 + 66) % 251) return 10;
        if (mode == 1 && nohuge_calls) return 11;
        free(p); fclose(fp);
    }
    advice_mode = 0;
    unsetenv("BWAOPT_THP");
    if (index_thp_enabled()) return 12;
    pid_t child = fork();
    if (!child) {
        FILE *fp = fopen(argv[1], "rb");
        void *p = index_malloc(32UL << 20);
        index_read(fp, p, 32UL << 20, 8);
        _exit(0);
    }
    int status = 0;
    if (child < 0 || waitpid(child, &status, 0) < 0 || !WIFEXITED(status) || WEXITSTATUS(status) != EXIT_FAILURE) return 6;
    if (remove(argv[1])) return 7;
    puts("PASS: boundary sizes, worker clamping, stdio offsets, forced THP fallback and short reads");
    return 0;
}
