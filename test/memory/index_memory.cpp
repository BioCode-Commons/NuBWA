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
#include <csignal>
#include <vector>
#include <cstring>

static const size_t huge = 2UL << 20;
static const size_t sizes[] = {1, huge - 1, huge, huge + 1, 8 * huge + 1, 8 * huge + 7};

static bool write_file(const char *path, size_t n)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return false;
    for (size_t i = 0; i < n; ++i) fputc(int((i * 17 + 66) % 251), fp);
    return fclose(fp) == 0;
}

static bool matches(const void *p, size_t n, size_t skip = 0)
{
    const unsigned char *data = static_cast<const unsigned char *>(p);
    for (size_t i = 0; i < n; ++i)
        if (data[i] != ((i + skip) * 17 + 66) % 251) return false;
    return true;
}

// Ordinary storage: boundary sizes, worker clamping and stdio offsets.
static int ordinary(const char *path)
{
    for (size_t n : sizes) {
        if (!write_file(path, n)) return 3;
        FILE *fp = fopen(path, "rb");
        for (int nt : {1, 2, 8, 16}) {
            rewind(fp);
            void *p = index_thp::allocate(index_thp::cp, n);
            memset(p, 0xa5, n);
            index_read(fp, p, n, nt);
            if (ftello(fp) != (off_t)n || !matches(p, n)) return 4;
            if (n > 1) {
                fseeko(fp, 1, SEEK_SET);
                index_read(fp, p, n - 1, nt);
                if (ftello(fp) != (off_t)n || !matches(p, n - 1, 1)) return 5;
            }
            index_thp::release(p);
        }
        fclose(fp);
    }
    if (index_thp::any_requested() || index_thp::find(nullptr)) return 12;
    return 0;
}

// Opted-in storage: the same bytes whatever the budget, coverage logged and
// the block unmapped on release.
static int opted_in(const char *path)
{
    for (size_t n : sizes) {
        if (!write_file(path, n)) return 21;
        for (int nt : {1, 3, 16}) {
            FILE *fp = fopen(path, "rb");
            fseeko(fp, n > 1, SEEK_SET);
            void *p = index_thp::allocate(index_thp::cp, n - (n > 1));
            if (!index_thp::find(p) || (uintptr_t(p) & (huge - 1))) return 22;
            index_read(fp, p, n - (n > 1), nt);
            if (ftello(fp) != (off_t)n || !matches(p, n - (n > 1), n > 1)) return 23;
            index_thp::release(p);
            if (index_thp::find(p)) return 24;
            fclose(fp);
        }
    }
    return 0;
}

// Collapse runs after start(); sealed blocks become read-only after it.
static int background(const char *path)
{
    const size_t n = 8 * huge + 7;
    if (!write_file(path, n)) return 31;
    FILE *fp = fopen(path, "rb");
    void *cp = index_thp::allocate(index_thp::cp, n);
    void *tsa = index_thp::allocate(index_thp::tsa, n);
    index_read(fp, cp, n, 4);
    rewind(fp);
    index_read(fp, tsa, n, 4);
    fclose(fp);
    if (!index_thp::seal(tsa, n)) return 32;
    index_thp::start();
    index_thp::finish();
    if (!matches(cp, n) || !matches(tsa, n)) return 33;
    pid_t child = fork();
    if (!child) {
        static_cast<volatile char *>(tsa)[0] = 1;
        _exit(0);
    }
    int status = 0;
    if (child < 0 || waitpid(child, &status, 0) < 0 || !WIFSIGNALED(status) || WTERMSIG(status) != SIGSEGV)
        return 34;
    index_thp::release(cp);
    index_thp::release(tsa);
    return 0;
}

// Unsupported advice is optional and must not fail a valid read.
static int advice_failures(const char *path)
{
    const size_t n = 8 * huge + 7;
    if (!write_file(path, n)) return 41;
    for (int mode : {1, 2}) {
        advice_mode = mode; huge_calls = nohuge_calls = 0;
        FILE *fp = fopen(path, "rb");
        void *p = index_thp::allocate(index_thp::cp, n);
        index_read(fp, p, n, 1);
        if (ftello(fp) != (off_t)n || (index_thp::any_requested() && huge_calls < 1) || !matches(p, n)) return 42;
        index_thp::release(p);
        fclose(fp);
    }
    advice_mode = 0;
    return 0;
}

// Unset BWAOPT_THP: the checkpoints and the text-SA sidecar when the kernel offers huge pages to madvise,
// with BWAOPT_FULL_INDEX the checkpoints, the reference and the pass-3 table instead, and nothing otherwise.
static int default_selection(const char *)
{
    char line[256] = {};
    FILE *f = fopen("/sys/kernel/mm/transparent_hugepage/enabled", "re");
    const bool offered = f && fgets(line, sizeof(line), f) && (strstr(line, "[always]") || strstr(line, "[madvise]"));
    if (f) fclose(f);
    const unsigned mask = index_thp::settings().mask;
    const char *full = getenv("BWAOPT_FULL_INDEX");
    const unsigned want = !offered ? 0u : (full && *full && strcmp(full, "0"))
        ? (1u << index_thp::cp | 1u << index_thp::ref | 1u << index_thp::p3) : (1u << index_thp::cp | 1u << index_thp::tsa);
    return mask == want ? 0 : 91;
}

// A short file fails the process.
static int short_read(const char *path)
{
    if (!write_file(path, huge)) return 51;
    FILE *fp = fopen(path, "rb");
    void *p = index_thp::allocate(index_thp::cp, 32UL << 20);
    index_read(fp, p, 32UL << 20, 8);
    return 52;
}

// Shared file mappings: any offset and length, at an address congruent to the offset modulo 2 MiB,
// advised for huge pages unless BWAOPT_THP=0, read-only, and unmapped by index_thp::release() after adopt().
static int shared(const char *path)
{
    const size_t n = 8 * huge + 7;
    if (!write_file(path, n)) return 71;
    const int fd = open(path, O_RDONLY);
    if (fd < 0) return 71;
    for (size_t offset : {size_t(0), size_t(1), size_t(48), size_t(4096), huge - 1, huge + 48, 3 * huge}) {
        for (size_t bytes : {size_t(1), size_t(4095), huge, n - offset}) {
            if (offset + bytes > n) continue;
            huge_calls = 0;
            const auto m = index_shared::map(fd, offset, bytes, index_shared::huge_advice());
            if (!m.data || m.bytes != bytes || m.data < m.base) return 72;
            if ((uintptr_t(m.data) - offset) % huge) return 73;
            if (!matches(m.data, bytes, offset)) return 74;
            if (index_shared::huge_advice() != (huge_calls == 1)) return 75;
            if (!index_shared::populate(m.data, bytes, 3)) return 76;
            index_thp::adopt(index_thp::cp, m);
            uint8_t *data = const_cast<uint8_t *>(m.data);
            if (!index_thp::find(data) || !index_thp::seal(data, bytes)) return 77;
            index_thp::release(data);
            if (index_thp::find(data)) return 78;
        }
    }
    const auto m = index_shared::map(fd, 0, n, true);
    pid_t child = fork();
    if (!child) {
        const_cast<volatile uint8_t *>(m.data)[0] = 1;
        _exit(0);
    }
    int status = 0;
    if (child < 0 || waitpid(child, &status, 0) < 0 || !WIFSIGNALED(status) || WTERMSIG(status) != SIGSEGV)
        return 79;
    munmap(m.base, m.length);
    close(fd);
    return 0;
}

static int run(const char *thp, const char *budget, int (*test)(const char *), const char *path, int expected = 0)
{
    pid_t child = fork();
    if (!child) {
        if (thp) setenv("BWAOPT_THP", thp, 1); else unsetenv("BWAOPT_THP");
        if (budget) setenv("BWAOPT_THP_BUDGET_MS", budget, 1); else unsetenv("BWAOPT_THP_BUDGET_MS");
        _exit(test(path));
    }
    int status = 0;
    if (child < 0 || waitpid(child, &status, 0) < 0 || !WIFEXITED(status)) return 60;
    if (WEXITSTATUS(status) != expected) {
        fprintf(stderr, "case BWAOPT_THP=%s budget=%s exited %d\n", thp ? thp : "(unset)",
                budget ? budget : "(default)", WEXITSTATUS(status));
        return 61;
    }
    return 0;
}

int main(int argc, char **argv)
{
    if (argc != 2) return 2;
    const char *path = argv[1];
    int rc = 0;
    rc = rc ? rc : run("0", nullptr, ordinary, path);
    rc = rc ? rc : run("cp", nullptr, opted_in, path);
    rc = rc ? rc : run("cp", "0", opted_in, path);
    rc = rc ? rc : run("cp", "1000000", opted_in, path);
    rc = rc ? rc : run("index", nullptr, opted_in, path);
    rc = rc ? rc : run("cp,tsa", nullptr, background, path);
    rc = rc ? rc : run("cp,tsa", "0", background, path);
    rc = rc ? rc : run("cp", nullptr, advice_failures, path);
    rc = rc ? rc : run("0", nullptr, advice_failures, path);
    rc = rc ? rc : run(nullptr, nullptr, default_selection, path);
    rc = rc ? rc : run("cp", nullptr, short_read, path, EXIT_FAILURE);
    rc = rc ? rc : run(nullptr, nullptr, short_read, path, EXIT_FAILURE);
    rc = rc ? rc : run(nullptr, nullptr, shared, path);
    rc = rc ? rc : run("0", nullptr, shared, path);
    rc = rc ? rc : run("cp,ref,p3", nullptr, shared, path);
    if (rc) return rc;
    if (remove(path)) return 7;
    puts("PASS: boundary sizes, worker clamping, stdio offsets, budgets, collapse, sealing, advice failures, short reads "
         "and shared mappings");
    return 0;
}
