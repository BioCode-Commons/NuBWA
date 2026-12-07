#include "kthread.h"
#include <atomic>
#include <cassert>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <vector>

static unsigned failed_mask, calls, creates, joins;
static std::vector<pthread_t> started;
extern "C" int __real_pthread_create(pthread_t *, const pthread_attr_t *, void *(*)(void *), void *);
extern "C" int __real_pthread_join(pthread_t, void **);
extern "C" int __wrap_pthread_create(pthread_t *t, const pthread_attr_t *a, void *(*fn)(void *), void *arg) {
    unsigned index = calls++;
    if (failed_mask & (1u << index)) return EAGAIN;
    int rc = __real_pthread_create(t, a, fn, arg);
    assert(rc == 0); ++creates; started.push_back(*t); return rc;
}
extern "C" int __wrap_pthread_join(pthread_t t, void **p) {
    bool found = false;
    for (auto &h : started) if (h && pthread_equal(t, h)) { found = true; h = 0; break; }
    assert(found); ++joins;
    int rc = __real_pthread_join(t, p); assert(rc == 0); return rc;
}
static std::vector<std::atomic<unsigned>> *visits;
static std::atomic<unsigned> active[8];
static void work(void *data, int begin, int size, int tid) {
    auto *w = static_cast<worker_t *>(data);
    assert(tid >= 0 && tid < w->nthreads);
    assert(failed_mask == 255 ? tid == 0 : !(failed_mask & (1u << tid)));
    assert(active[tid].fetch_add(1) == 0);
    assert(begin >= 0 && size > 0 && size <= BATCH_SIZE);
    assert(begin % BATCH_SIZE == 0);
    for (int i = begin; i < begin + size; ++i) {
        assert(size_t(i) < visits->size());
        assert((*visits)[i].fetch_add(1) == 0);
    }
    assert(active[tid].fetch_sub(1) == 1);
}
int main(int argc, char **argv) {
    worker_t w = {}; w.nthreads = 8;
    unsigned first = argc > 1 ? strtoul(argv[1], nullptr, 0) : 0;
    unsigned end = argc > 1 ? first + 1 : 256;
    const int sizes[] = {0, 1, BATCH_SIZE - 1, BATCH_SIZE, BATCH_SIZE + 1, BATCH_SIZE * 23 + 17};
    for (unsigned mask = first; mask < end; ++mask) for (int n : sizes) {
        failed_mask = mask; calls = creates = joins = 0; started.clear();
        std::vector<std::atomic<unsigned>> seen(n); visits = &seen;
        for (auto &v : seen) v.store(0);
        kt_for(work, &w, n);
        assert(calls == 8 && creates == joins);
        for (auto &v : seen) assert(v.load() == 1);
        for (auto &v : active) assert(v.load() == 0);
    }
    printf("PASS: kt_for failure masks [%u,%u), six chunk extents each\n", first, end);
}
