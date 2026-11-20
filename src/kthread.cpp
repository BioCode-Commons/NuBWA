/*************************************************************************************
                           The MIT License

   Copyright Attractive Chaos <attractor@live.co.uk>
   BWA-MEM2  (Sequence alignment using Burrows-Wheeler Transform),

   Permission is hereby granted, free of charge, to any person obtaining
   a copy of this software and associated documentation files (the
   "Software"), to deal in the Software without restriction, including
   without limitation the rights to use, copy, modify, merge, publish,
   distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to
   the following conditions:

   The above copyright notice and this permission notice shall be
   included in all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
   SOFTWARE.

   Modified Copyright (C) 2019  Intel Corporation, Heng Li.
   Authors: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>;
         Heng Li <hli@jimmy.harvard.edu>.
*****************************************************************************************/

#include "kthread.h"
#ifdef BWAOPT_FIRST_BWT_PILOT
#include "first_bwt.h"
#endif
#include <stdio.h>

#ifdef BWAOPT_FIRST_BWT_MARKERS
struct MeasuredFor : kt_for_t { uint64_t *worker_cpu_ns; };
#endif

#if AFF && (__linux__)
extern int affy[256];
#endif

extern tprof_row tprof[LIM_R];

static inline long steal_work(kt_for_t *t)
{
	int i, min_i = -1;
	long k, min = LONG_MAX;
	for (i = 0; i < t->n_threads; ++i)
		if (min > t->w[i].i) min = t->w[i].i, min_i = i;
	k = __sync_fetch_and_add(&t->w[min_i].i, t->n_threads);
	// return k >= t->n? -1 : k;
	return k*BATCH_SIZE >= t->n? -1 : k;
}

/******** Current working code *********/
static void *ktf_worker(void *data)
{
	ktf_worker_t *w = (ktf_worker_t*)data;
	long i;
	int tid = w->i;
#ifdef BWAOPT_FIRST_BWT_MARKERS
    auto &launch = *static_cast<MeasuredFor *>(w->t);
    auto *samples = launch.worker_cpu_ns;
    const uint64_t cpu_start = samples ? first_bwt::thread_cpu_ns() : 0;
#endif

#if AFF && (__linux__)
	fprintf(stderr, "i: %d, CPU: %d\n", tid , sched_getcpu());
#endif
	
	for (;;) {
		i = __sync_fetch_and_add(&w->i, w->t->n_threads);
		int st = i * BATCH_SIZE;
		if (st >= w->t->n) break;
		int ed = (i + 1) * BATCH_SIZE < w->t->n? (i + 1) * BATCH_SIZE : w->t->n;
		// w->t->func(w->t->data, st, ed-st, tid);
        w->t->func(w->t->data, st, ed-st, w - w->t->w);
	}

	while ((i = steal_work(w->t)) >= 0) {
		int st = i * BATCH_SIZE;
		int ed = (i + 1) * BATCH_SIZE < w->t->n? (i + 1) * BATCH_SIZE : w->t->n;
		w->t->func(w->t->data, st, ed-st, w - w->t->w);
	}
#ifdef BWAOPT_FIRST_BWT_MARKERS
    if (samples) samples[w - w->t->w] = first_bwt::thread_cpu_ns() - cpu_start;
#endif
	return 0;
}

#ifdef BWAOPT_FIRST_BWT_PILOT
bool first_bwt::launch(int threads, void (*func)(void*, int, int, int), void *data, int n,
                       void (*after_launch)(void*), void *action, uint64_t *worker_cpu_ns)
#else
bool kt_for(void (*func)(void*, int, int, int), void *data, int n,
            void (*after_launch)(void*), void *action)
#endif
{
	int i;
#ifdef BWAOPT_FIRST_BWT_MARKERS
    MeasuredFor t;
#else
    kt_for_t t;
#endif
	pthread_t *tid;
#ifdef BWAOPT_FIRST_BWT_PILOT
    t.func = func, t.data = data, t.n_threads = threads, t.n = n;
#else
	worker_t *w = (worker_t*) data;
	t.func = func, t.data = data, t.n_threads = w->nthreads, t.n = n;
#endif
#ifdef BWAOPT_FIRST_BWT_MARKERS
    uint64_t worker_samples[MAX_THREADS]{};
    assert(t.n_threads <= MAX_THREADS);
    t.worker_cpu_ns = worker_cpu_ns ? worker_samples : nullptr;
#endif
	t.w = (ktf_worker_t*) malloc (t.n_threads * sizeof(ktf_worker_t));
    assert(t.w != NULL);
	tid = (pthread_t*) malloc (t.n_threads * sizeof(pthread_t));
    assert(tid != NULL);
	for (i = 0; i < t.n_threads; ++i)
		t.w[i].t = &t, t.w[i].i = i;

	pthread_attr_t attr;
    pthread_attr_init(&attr);
	
	// printf("getcpu: %d\n", sched_getcpu());
	int started = 0;
	for (i = 0; i < t.n_threads; ++i) {
#if AFF && (__linux__)
		cpu_set_t cpus;
		CPU_ZERO(&cpus);
		// CPU_SET(i, &cpus);
		CPU_SET(affy[i], &cpus);
		pthread_attr_setaffinity_np(&attr, sizeof(cpu_set_t), &cpus);	
		if (pthread_create(&tid[started], &attr, ktf_worker, &t.w[i]) == 0) ++started;
#else
		if (pthread_create(&tid[started], NULL, ktf_worker, &t.w[i]) == 0) ++started;
#endif
	}
	// Created workers steal all logical slots, including slots whose thread
	// could not start. If none started, the caller handles the complete queue.
	if (started < t.n_threads)
		fprintf(stderr, "[W::kt_for] Started %d of %d workers; completing work with available threads\n", started, t.n_threads);
	const bool full_launch = started > 0 && started == t.n_threads;
	if (full_launch && after_launch) after_launch(action);
	if (started == 0) ktf_worker(&t.w[0]);
	for (i = 0; i < started; ++i) pthread_join(tid[i], 0);
#ifdef BWAOPT_FIRST_BWT_MARKERS
    if (worker_cpu_ns) {
        *worker_cpu_ns = 0;
        for (i = 0; i < t.n_threads; ++i) *worker_cpu_ns += worker_samples[i];
    }
#endif

    pthread_attr_destroy(&attr);
    free(t.w);
	free(tid);
    return full_launch;
}

#ifdef BWAOPT_FIRST_BWT_PILOT
bool kt_for(void (*func)(void*, int, int, int), void *data, int n,
            void (*after_launch)(void*), void *action)
{
    return first_bwt::launch(static_cast<worker_t *>(data)->nthreads, func, data, n, after_launch, action);
}
#endif

void kt_for(void (*func)(void*, int, int, int), void *data, int n)
{
    kt_for(func, data, n, nullptr, nullptr);
}
