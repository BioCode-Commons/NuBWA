#ifndef NUBWA_FULL_SA_QUEUE_H
#define NUBWA_FULL_SA_QUEUE_H

#include <cstddef>
#include <cstdint>

namespace sa_lookup {

// Requests retire in enumeration order. A duplicate can therefore name an
// earlier output even when its original lookup is still in the queue.
template<class Index> class FullSAQueue {
    static constexpr size_t capacity = 32;
    struct Request { int64_t row_or_source; size_t slot; };
    alignas(64) Request pending_[capacity];
    const Index &index_;
    int64_t *coordinates_;
    size_t issued_ = 0;

    void retire(const Request &request)
    {
        coordinates_[request.slot] = request.row_or_source < 0
            ? coordinates_[static_cast<size_t>(~request.row_or_source)]
            : index_.locate(static_cast<uint64_t>(request.row_or_source));
    }

public:
    FullSAQueue(const Index &index, int64_t *coordinates)
        : index_(index), coordinates_(coordinates) {}

    void push(int64_t row_or_source, size_t slot)
    {
        if (row_or_source >= 0) index_.prefetch(static_cast<uint64_t>(row_or_source));
        auto &request = pending_[issued_ & (capacity - 1)];
        if (issued_ >= capacity) retire(request);
        request = {row_or_source, slot};
        ++issued_;
    }

    void finish()
    {
        const size_t first = issued_ > capacity ? issued_ - capacity : 0;
        for (size_t i = first; i < issued_; ++i)
            retire(pending_[i & (capacity - 1)]);
    }
};

} // namespace sa_lookup
#endif
