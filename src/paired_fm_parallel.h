#ifndef BWAOPT_PAIRED_FM_PARALLEL_H
#define BWAOPT_PAIRED_FM_PARALLEL_H

#include <algorithm>
#include <atomic>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

namespace paired_fm {

template<class Work>
void parallel_chunks(size_t count, unsigned workers, Work work)
{
    const size_t threads = std::min<size_t>(count, workers);
    if (threads <= 1) {
        for (size_t i = 0; i < count; ++i)
            work(i);
        return;
    }

    std::atomic<size_t> next{0};
    std::atomic<bool> stopped{false};
    std::exception_ptr error;
    std::mutex error_mutex;
    auto fail = [&] {
        stopped.store(true, std::memory_order_relaxed);
        std::lock_guard<std::mutex> lock(error_mutex);
        if (!error)
            error = std::current_exception();
    };
    auto run = [&] {
        try {
            while (!stopped.load(std::memory_order_relaxed)) {
                const size_t chunk = next.fetch_add(1, std::memory_order_relaxed);
                if (chunk >= count)
                    break;
                work(chunk);
            }
        } catch (...) {
            fail();
        }
    };
    std::vector<std::thread> pool;
    pool.reserve(threads - 1);
    try {
        for (size_t i = 1; i < threads; ++i)
            pool.emplace_back(run);
        run();
    } catch (...) {
        fail();
    }
    for (auto &thread : pool)
        thread.join();
    if (error)
        std::rethrow_exception(error);
}

} // namespace paired_fm

#endif
