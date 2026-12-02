#define _GNU_SOURCE
#include <dlfcn.h>
#include <errno.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static int fault(const char *name)
{
    /* The tests start the processes under test through timeout(1), which
     * inherits this preload; some timeout builds allocate 90 bytes for a long
     * argument, so faults are injected only in the processes under test. */
    if (!strcmp(program_invocation_short_name, "timeout") ||
        !strcmp(program_invocation_short_name, "coreutils"))
        return 0;
    const char *value = getenv("NUBWA_TEST_PIPELINE_FAULT");
    return value && strcmp(value, name) == 0;
}

static void injected(void)
{
    static const char message[] = "fixture injected failure\n";
    write(STDERR_FILENO, message, sizeof(message) - 1);
}

static pthread_t first_worker;
static int have_first_worker;

int pthread_create(pthread_t *thread, const pthread_attr_t *attr,
                   void *(*start)(void *), void *arg)
{
    static unsigned calls;
    if (fault("create-all") || (fault("create-first") && calls++ == 0)) {
        injected();
        return EAGAIN;
    }
    int (*real)(pthread_t *, const pthread_attr_t *, void *(*)(void *), void *) =
        dlsym(RTLD_NEXT, "pthread_create");
    int result = real(thread, attr, start, arg);
    if (!result && fault("join-pipeio") && !have_first_worker) {
        first_worker = *thread;
        have_first_worker = 1;
    }
    return result;
}

int pthread_join(pthread_t thread, void **result)
{
    // Model a pthread implementation that rejects a missing worker ID.
    if (!thread && (fault("create-all") || fault("create-first"))) return ESRCH;
    if (fault("join") || (fault("join-pipeio") && have_first_worker &&
                         pthread_equal(first_worker, thread))) {
        injected();
        return EINVAL;
    }
    int (*real)(pthread_t, void **) = dlsym(RTLD_NEXT, "pthread_join");
    return real(thread, result);
}

char *strdup(const char *value)
{
    if ((fault("quality") || fault("packed-quality")) &&
        strlen(value) == 41 && strspn(value, "J") == 41) {
        injected();
        errno = ENOMEM;
        return NULL;
    }
    char *(*real)(const char *) = dlsym(RTLD_NEXT, "strdup");
    return real(value);
}

void *realloc(void *old, size_t size)
{
    if (old && size == 512 * 48 && fault("growth")) {
        injected();
        errno = ENOMEM;
        return NULL;
    }
    void *(*real)(void *, size_t) = dlsym(RTLD_NEXT, "realloc");
    return real(old, size);
}

void *malloc(size_t size)
{
    /* First pair: 6 bytes for the name and 42 each for bases and qualities. */
    if ((size == 90 && fault("packed-quality")) || (size == 8u << 20 && fault("writer"))) {
        injected();
        errno = ENOMEM;
        return NULL;
    }
    void *(*real)(size_t) = dlsym(RTLD_NEXT, "malloc");
    return real(size);
}
