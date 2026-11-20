#ifndef BWA_EXPANDED_REFERENCE_H
#define BWA_EXPANDED_REFERENCE_H

#include "teardown_overlap.h"
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <sys/mman.h>
#include <unistd.h>

namespace teardown {

// The slot is the application-owned pointer borrowed by ALN. The loader
// establishes either heap ownership or a mapping and its retained descriptor.
class ExpandedReference {
    uint8_t *&slot_;
    size_t mapped_bytes_ = 0;
    int mapped_fd_ = -1;

public:
    explicit ExpandedReference(uint8_t *&slot) : slot_(slot) {}
    ExpandedReference(const ExpandedReference &) = delete;
    ExpandedReference &operator=(const ExpandedReference &) = delete;
    ~ExpandedReference() { release("normal"); }

    const uint8_t *view() const { return slot_; }

    void adopt_mapping(void *mapping, size_t bytes, int fd)
    {
        assert(!slot_ && bytes && fd >= 0);
        slot_ = static_cast<uint8_t *>(mapping);
        mapped_bytes_ = bytes;
        mapped_fd_ = fd;
    }

    void release(const char *phase)
    {
        uint8_t *data = slot_;
        if (!data) return;
        slot_ = nullptr;
        if (mapped_fd_ < 0) {
            teardown::release(data, "ref0123", phase);
            return;
        }

        const bool report = report_enabled();
        const uint64_t begin = report ? monotonic_ns() : 0;
        munmap(data, mapped_bytes_);
        close(mapped_fd_);
        mapped_bytes_ = 0;
        mapped_fd_ = -1;
        if (report) {
            const uint64_t end = monotonic_ns();
            std::fprintf(stderr, "[TEARDOWN] release=ref0123 phase=%s begin_ns=%llu end_ns=%llu elapsed_ns=%llu\n",
                         phase, (unsigned long long)begin, (unsigned long long)end,
                         (unsigned long long)(end - begin));
        }
    }
};

} // namespace teardown
#endif
