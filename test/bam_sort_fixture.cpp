#include "bam_sort.h"
#include "bam_sort_budget.h"
#include "run_trace.h"
#include <array>
#include <atomic>
#include <chrono>
#include <thread>
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string_view>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>
#include <sys/mman.h>
#include <sys/resource.h>
#include <unistd.h>
#include <htslib/hts_endian.h>

namespace {
using bam_sort_budget::cgroup_headroom;
using bam_sort_budget::resident_arena;

constexpr size_t GiB = size_t{1} << 30;
constexpr size_t limit = 51 * GiB;
constexpr size_t anon_shmem = 18 * GiB;
constexpr size_t image = 20 * GiB;
constexpr size_t other_usage = 2 * GiB;
constexpr size_t reserve = 5 * GiB;
// Both processes map the same image. Only the scope that owns the charge
// has those file pages in memory.current.
static_assert(resident_arena(cgroup_headroom(limit, anon_shmem + other_usage, anon_shmem),
                             reserve) == 8 * GiB);
static_assert(resident_arena(cgroup_headroom(limit, anon_shmem + other_usage + image, anon_shmem),
                             reserve) == (6 * GiB * 15) / 16);
static_assert(cgroup_headroom(limit, 16 * GiB, anon_shmem) == 33 * GiB);
static_assert(cgroup_headroom(limit, std::nullopt, anon_shmem) == 0);
static_assert(cgroup_headroom(limit, limit + GiB, anon_shmem) == 0);
// Clean, unmapped page cache (for example FASTQ pages already read) is reclaimable room; it never lowers
// the anon and shmem floor.
static_assert(cgroup_headroom(limit, limit, anon_shmem, 30 * GiB) == 30 * GiB);
static_assert(cgroup_headroom(limit, 50 * GiB, anon_shmem, 40 * GiB) == limit - anon_shmem);
static_assert(cgroup_headroom(limit, 16 * GiB, anon_shmem, 20 * GiB) == limit - anon_shmem);
static_assert(cgroup_headroom(limit, std::nullopt, anon_shmem, 30 * GiB) == 0);
} // namespace

static bool fail_next_mapping = false;
// The sorter's slab mappings: the fixture maps its own regions directly.
static std::atomic<size_t> slab_bytes{0}, slab_peak{0};

extern "C" void *__real_mmap(void *, size_t, int, int, int, off_t);
extern "C" int __real_munmap(void *, size_t);
extern "C" void *__wrap_mmap(void *base, size_t length, int prot, int flags, int fd, off_t offset)
{
    if (std::exchange(fail_next_mapping, false)) {
        errno = ENOMEM;
        return MAP_FAILED;
    }
    void *mapped = __real_mmap(base, length, prot, flags, fd, offset);
    if (mapped != MAP_FAILED) {
        const size_t live = slab_bytes.fetch_add(length) + length;
        for (size_t peak = slab_peak.load(); live > peak && !slab_peak.compare_exchange_weak(peak, live); ) {}
    }
    return mapped;
}

extern "C" int __wrap_munmap(void *base, size_t length)
{
    const int status = __real_munmap(base, length);
    if (status == 0) slab_bytes.fetch_sub(length);
    return status;
}

// "final-bad-alloc": the next large array allocation, the final arena sort's
// key array, fails once.
static std::atomic<bool> fail_next_array{false};

void *operator new[](size_t size)
{
    if (size >= (64 << 10) && fail_next_array.exchange(false)) throw std::bad_alloc();
    if (void *memory = malloc(size ? size : 1)) return memory;
    throw std::bad_alloc();
}

void operator delete[](void *memory) noexcept { free(memory); }
void operator delete[](void *memory, size_t) noexcept { free(memory); }

static size_t address_space_left()
{
    size_t pages;
    struct rlimit limit;
    if (!(std::ifstream("/proc/self/statm") >> pages) ||
        getrlimit(RLIMIT_AS, &limit) != 0 || limit.rlim_cur == RLIM_INFINITY)
        throw std::runtime_error("missing fixture address-space limit");
    const size_t used = pages * sysconf(_SC_PAGESIZE);
    return limit.rlim_cur > used ? limit.rlim_cur - used : 0;
}

int main(int argc, char **argv)
{
    if (argc < 6 || argc > 8) return 2;
    const bool csi = std::string_view(argv[5]) == "csi";
    const bool automatic = argc >= 7 && std::string_view(argv[6]) == "auto";
    const std::optional<size_t> arena_memory = automatic ? std::nullopt :
        std::optional<size_t>(argc >= 7 ? std::stoull(argv[6]) : 0);
    const std::string_view failure = argc == 8 ? argv[7] : "";
    const int threads = std::atoi(argv[4]);
    RunTrace trace(true, false);
    const char *memory = std::getenv("NUBWA_TEST_SORT_MEMORY");
    BamSorter sorter(argv[1], memory ? std::stoull(memory) : 1 << 20, &trace, arena_memory, threads);
    const char *reserve = std::getenv("NUBWA_TEST_ALIGNER_RESERVE");
    std::array<uint8_t, 4> word;
    auto read_exact = [&](char *data, size_t size) {
        if (!std::cin.read(data, size)) throw std::runtime_error("short fixture input");
        sorter.write(data, size);
    };
    auto read_word = [&]() {
        read_exact(reinterpret_cast<char *>(word.data()), word.size());
        return le_to_u32(word.data());
    };
    read_word(); // Magic.
    std::vector<char> buffer(read_word());
    read_exact(buffer.data(), buffer.size());
    const size_t n_refs = read_word();
    for (size_t i = 0; i < n_refs; ++i) {
        buffer.resize(read_word());
        read_exact(buffer.data(), buffer.size());
        read_word();
    }
    sorter.header_complete();
    size_t aligner_growth = 0;
    if (reserve) {
        sorter.set_aligner_reserve(std::stoull(reserve));
        const size_t remaining = address_space_left();
        if (remaining <= (4 << 20)) throw std::runtime_error("fixture needs address-space headroom");
        aligner_growth = remaining - (4 << 20);
    }
    if (failure == "full-drains") sorter.set_full_drains_only();
    if (automatic) sorter.begin_batch();
    constexpr size_t records_per_block = 137;
    std::vector<std::vector<char>> blocks(threads);
    std::vector<bseq1_t> slots(threads);
    size_t ordinal = 0, batch_size = 0;
    const auto flush = [&] {
        const size_t n = (batch_size + records_per_block - 1) / records_per_block;
        for (size_t i = 0; i < n; ++i) {
            const size_t bytes = blocks[i].size();
            slots[i].sam = static_cast<char *>(malloc(sizeof(bytes) + bytes));
            if (!slots[i].sam) throw std::bad_alloc();
            memcpy(slots[i].sam, &bytes, sizeof(bytes));
            memcpy(slots[i].sam + sizeof(bytes), blocks[i].data(), bytes);
        }
        void *ballast = nullptr;
        size_t ballast_size = 0;
        // Let a background drain fail before the next batch starts.
        if (failure == "drain-failure") std::this_thread::sleep_for(std::chrono::milliseconds(20));
        sorter.begin_batch();
        // Submit in reverse input order to emulate out-of-order worker completion.
        for (size_t i = n; i-- > 0; ) {
            const bool second_append = ordinal == batch_size && i == n - 2;
            if (second_append && failure == "forced-failure") fail_next_mapping = true;
            if (second_append && failure == "rlimit") {
                // Consume the remaining address space while the first block
                // is live. Keep the ballast mapped through the spill retry.
                const size_t remaining = address_space_left();
                if (remaining <= (1 << 20))
                    throw std::runtime_error("fixture could not reserve address-space ballast");
                ballast_size = remaining - (1 << 20);
                ballast = __real_mmap(nullptr, ballast_size, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
                if (ballast == MAP_FAILED) throw std::runtime_error("fixture ballast allocation failed");
            }
            auto &block = blocks[i];
            char *encoded = slots[i].sam;
            slots[i].sam = sorter.append_block(i, encoded, block.size(),
                                               std::min(records_per_block, batch_size - i * records_per_block));
            if (slots[i].sam != encoded) free(encoded);
            if (second_append && (failure == "forced-failure" || failure == "rlimit") && slots[i].sam != encoded)
                throw std::runtime_error("fixture arena allocation unexpectedly succeeded");
            block.clear();
        }
        sorter.finish_batch(slots.data(), n, 1);
        if (ballast) __real_munmap(ballast, ballast_size);
        // Mapped slabs, charged or cached, and the sort-key charge stay
        // within an explicit budget.
        if (!automatic && arena_memory && slab_bytes.load() + sorter.key_charge() > *arena_memory)
            throw std::runtime_error("fixture slab mappings and sort keys exceed the arena budget");
        batch_size = 0;
    };
    while (std::cin.read(reinterpret_cast<char *>(word.data()), word.size())) {
        const size_t size = le_to_u32(word.data());
        buffer.resize(size + word.size());
        std::copy(word.begin(), word.end(), buffer.begin());
        if (!std::cin.read(buffer.data() + word.size(), size))
            throw std::runtime_error("truncated fixture record");
        ++ordinal;
        if (sorter.collects_blocks()) {
            auto &block = blocks[batch_size / records_per_block];
            block.insert(block.end(), buffer.begin(), buffer.end());
            if (++batch_size == blocks.size() * records_per_block) flush();
        } else {
            sorter.write(buffer.data(), buffer.size());
        }
        if (aligner_growth && ordinal == blocks.size() * records_per_block) {
            // Simulate the aligner admitting its next batch while slabs are live.
            void *next = __real_mmap(nullptr, aligner_growth, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
            if (next == MAP_FAILED) throw std::runtime_error("fixture aligner reserve mmap failed");
            __real_munmap(next, aligner_growth);
        }
    }
    if (batch_size) flush();
    if (failure == "final-bad-alloc") fail_next_array = true;
    sorter.finish(argv[2], argv[3], arena_memory != 0 ? 6 : 1, threads, csi);
    std::cerr << "[fixture] slab peak=" << slab_peak.load() << " after_finish=" << slab_bytes.load() << "\n";
    // After an allocation recovery of the last arena, every slab is unmapped
    // before the merge budget is measured.
    if (failure == "final-bad-alloc" && slab_bytes.load())
        throw std::runtime_error("fixture slabs still mapped after finish");
}
