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
#include "utils.h"
#include "first_bwt.h"
#include <stdio.h>
#include <sched.h>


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
	// Last access to the shared state: kt_for may return once every worker is here.
	__atomic_add_fetch(&w->t->finished, 1, __ATOMIC_RELEASE);
	return 0;
}

bool first_bwt::launch(int threads, void (*func)(void*, int, int, int), void *data, int n,
                       void (*after_launch)(void*), void *action)
{
	int i;
    kt_for_t t;
	pthread_t *tid;
    t.func = func, t.data = data, t.n_threads = threads, t.n = n;
	t.finished = 0;
	t.w = (ktf_worker_t*) malloc (t.n_threads * sizeof(ktf_worker_t));
    if (!t.w) err_fatal_simple("out of memory allocating worker state");
	tid = (pthread_t*) malloc (t.n_threads * sizeof(pthread_t));
    if (!tid) err_fatal_simple("out of memory allocating worker handles");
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
	// A failed join must not return while a worker still uses t or the batch:
	// wait for every started worker to leave ktf_worker before going on.
	bool join_failed = false;
	for (i = 0; i < started; ++i)
		if (pthread_join(tid[i], 0) != 0) join_failed = true;
	if (join_failed) {
		const int expected = started + (started == 0);
		while (__atomic_load_n(&t.finished, __ATOMIC_ACQUIRE) < expected) sched_yield();
	}

    pthread_attr_destroy(&attr);
    free(t.w);
	free(tid);
    return full_launch;
}

bool kt_for(void (*func)(void*, int, int, int), void *data, int n,
            void (*after_launch)(void*), void *action)
{
    return first_bwt::launch(static_cast<worker_t *>(data)->nthreads, func, data, n, after_launch, action);
}

void kt_for(void (*func)(void*, int, int, int), void *data, int n)
{
    kt_for(func, data, n, nullptr, nullptr);
}
