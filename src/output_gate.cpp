/* Output gate shared by every pipeline (see mem_out_batch_written in bwamem.h). */
#include "bwamem.h"
#include <pthread.h>
#include <atomic>

static std::atomic<int64_t> written(0);
static std::atomic<bool> enabled(true);
static pthread_mutex_t gate_mu = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t gate_cv = PTHREAD_COND_INITIALIZER;
static void (*listener)(void *) = nullptr;
static void *listener_arg = nullptr;

void mem_out_batch_written(void)
{
    pthread_mutex_lock(&gate_mu);
    written.fetch_add(1);
    pthread_cond_broadcast(&gate_cv);
    void (*notify)(void *) = listener;
    void *arg = listener_arg;
    pthread_mutex_unlock(&gate_mu);
    if (notify) notify(arg);
}

void mem_out_gate(bool on)
{
    enabled.store(on);
}

bool mem_out_open(int64_t k)
{
    return !enabled.load() || written.load() >= k;
}

void mem_out_wait(int64_t k)
{
    if (mem_out_open(k)) return;
    pthread_mutex_lock(&gate_mu);
    while (!mem_out_open(k)) pthread_cond_wait(&gate_cv, &gate_mu);
    pthread_mutex_unlock(&gate_mu);
}

int64_t mem_out_written(void)
{
    return written.load();
}

void mem_out_listen(void (*notify)(void *), void *arg)
{
    pthread_mutex_lock(&gate_mu);
    listener = notify;
    listener_arg = arg;
    pthread_mutex_unlock(&gate_mu);
}
