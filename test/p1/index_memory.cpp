#include "index_memory.h"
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
