#ifndef BWA_BAM_SORT_BUDGET_H
#define BWA_BAM_SORT_BUDGET_H

#include <algorithm>
#include <cstddef>
#include <optional>

namespace bam_sort_budget {

constexpr std::size_t headroom(std::size_t limit, std::size_t used)
{
    return limit > used ? limit - used : 0;
}

// RECLAIMABLE: clean page cache charged to the group that no process maps (memory.stat), which the kernel
// reclaims before the group reaches its limit, for example FASTQ pages already read. Mapped file pages, such
// as the index, and anon and shmem memory stay charged.
constexpr std::size_t cgroup_headroom(std::size_t limit, std::optional<std::size_t> current,
                                      std::size_t anon_shmem, std::size_t reclaimable = 0)
{
    const std::size_t used = current ? headroom(*current, reclaimable) : limit;
    return headroom(limit, std::max(used, anon_shmem));
}

constexpr std::size_t with_margin(std::size_t bytes)
{
    return bytes - bytes / 16;
}

constexpr std::size_t resident_arena(std::size_t physical, std::size_t reserve)
{
    return std::min(std::size_t{8} << 30, with_margin(headroom(physical, reserve)));
}

} // namespace bam_sort_budget

#endif
