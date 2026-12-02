// Build after libbwa.a (use the same ISA):
// g++-15 -std=c++17 -O2 -mavx512bw -Isrc test/sa_lookup_test.cpp \
//   -L. -lbwa -Lext/safestringlib -lsafestring -lz -lpthread -lm -o sa_lookup_test
// Run: sa_lookup_test <small reference index prefix> <different index prefix>
#include <algorithm>
#include <cassert>
#include <cerrno>
#include <cstdio>
#include <random>
#include <thread>
#include <vector>
#include "FMI_search.h"
#include "sa_row_cache.h"

#ifdef SA_TEST_ALLOC_FAILURE
static bool fail_request_allocation;
static int failed_request_allocations;

extern "C" int __real_posix_memalign(void **, size_t, size_t);
extern "C" int __wrap_posix_memalign(void **pointer, size_t alignment, size_t bytes)
{
    if (fail_request_allocation) {
        ++failed_request_allocations;
        return ENOMEM;
    }
    return __real_posix_memalign(pointer, alignment, bytes);
}
#endif

// The unchanged call_one_step is the oracle used by the original prefetch
// loop. In particular it returns zero on the sentinel, even after LF steps.
static std::vector<int64_t> original(FMI_search &fmi,
                                      const std::vector<SMEM> &seeds, int max_occ)
{
    std::vector<int64_t> result;
    if (max_occ <= 0) return result;
    for (const auto &seed : seeds) {
        const int64_t step = seed.s > max_occ ? seed.s / max_occ : 1;
        int n = 0;
        for (int64_t row = seed.k; row < seed.k + seed.s && n < max_occ;
             row += step, ++n) {
            int64_t pos = row, offset = 0, value;
            while (!fmi.call_one_step(pos, value, offset)) pos = value;
            result.push_back(value);
        }
    }
    return result;
}

static void check(FMI_search &fmi, std::vector<SMEM> seeds, int max_occ)
{
    const auto expected = original(fmi, seeds, max_occ);
    const int64_t guard = -123456789;
    std::vector<int64_t> actual(expected.size() + 2, guard);
    int64_t count = 7, id = 11;
    fmi.get_sa_entries_prefetch(seeds.data(), actual.data() + 1, &count,
                               seeds.size(), max_occ, 0, id);
    assert(count == 7 + (int64_t)expected.size());
    assert(id == 11 + (int64_t)expected.size());
    assert(actual.front() == guard && actual.back() == guard);
    assert(std::equal(expected.begin(), expected.end(), actual.begin() + 1));
    const auto &cache = sa_lookup::row_cache();
    assert(cache.duplicate_count <= cache.duplicate_limit);
    assert(cache.requests.capacity <= sa_lookup::retained_slots * 2 * sizeof(int64_t));
}

static SMEM interval(int64_t row, int64_t size = 1)
{
    SMEM seed = {};
    seed.k = row;
    seed.s = size;
    return seed;
}

static void randomized(FMI_search &fmi, uint64_t seed)
{
    std::mt19937_64 rng(seed);
    const int64_t len = fmi.reference_seq_len;
    for (int trial = 0; trial < 1000; ++trial) {
        std::vector<SMEM> seeds;
        const int n = rng() % 100;
        for (int i = 0; i < n; ++i) {
            if (i && rng() % 3 == 0) {
                seeds.push_back(seeds[rng() % i]);
            } else {
                const int64_t row = rng() % len;
                seeds.push_back(interval(row, std::min<int64_t>(rng() % 80, len - row)));
            }
        }
        check(fmi, seeds, 1 + rng() % 50);
    }
}

int main(int argc, char **argv)
{
    assert(argc == 3);
    FMI_search fmi(argv[1]);
    fmi.load_index();
    check(fmi, {}, 1);
    check(fmi, {interval(0, 0)}, 1);
    check(fmi, {interval(0, 32)}, 0);
    check(fmi, {interval(0, 32)}, INT32_MAX);
#ifdef SA_TEST_ALLOC_FAILURE
    auto &requests = sa_lookup::row_cache().requests;
    // Fail the initial retained growth and the transient oversized allocation.
    for (const size_t n : {size_t(37), sa_lookup::retained_slots + 1}) {
        const auto old_capacity = requests.capacity;
        std::vector<SMEM> seeds(n, interval(fmi.sentinel_index));
        for (size_t i = 1; i < n; ++i) seeds[i] = interval(i % fmi.reference_seq_len);
        fail_request_allocation = true;
        failed_request_allocations = 0;
        check(fmi, seeds, 1);
        fail_request_allocation = false;
        assert(failed_request_allocations == 1 && requests.capacity == old_capacity);
        check(fmi, {interval(0), interval(0)}, 1);
    }
#endif
    // The uncapped sum exceeds INT32_MAX even on the small index.
    const auto wide_intervals = 1 + INT32_MAX / fmi.reference_seq_len;
    check(fmi, std::vector<SMEM>(wide_intervals, interval(0, fmi.reference_seq_len)), 1);
    // Every row includes sampled rows, both checkpoint edges, the sentinel,
    // and walks which reach the sentinel after one or more steps.
    for (int64_t row = 0; row < fmi.reference_seq_len; row += 1024)
        check(fmi, {interval(row, std::min<int64_t>(1024, fmi.reference_seq_len - row))}, 1024);
    for (int n : {1, 19, 20, 21, 10000}) {
        check(fmi, std::vector<SMEM>(n, interval(fmi.sentinel_index)), 1);
        check(fmi, std::vector<SMEM>(n, interval(fmi.reference_seq_len - 1)), 1);
    }
    // Distinct rows leave all 19/20/21 initial walk slots active.
    for (int n : {19, 20, 21}) {
        check(fmi, {interval(1, n)}, n);
        assert(sa_lookup::row_cache().duplicate_count == 0);
    }
    auto &cache = sa_lookup::row_cache();
    for (unsigned n : {cache.duplicate_limit, cache.duplicate_limit + 1,
                       cache.duplicate_limit + 2, 100000U}) {
        check(fmi, std::vector<SMEM>(n, interval(fmi.reference_seq_len - 1)), 1);
        assert(cache.duplicate_count == std::min<unsigned>(n - 1, cache.duplicate_limit));
        check(fmi, {interval(0), interval(0)}, 1);
        assert(cache.duplicate_count == 1);
        check(fmi, {}, 1);
        assert(cache.duplicate_count == 0);
    }
    // Exhaust one read's duplicate quota and overlap its rows with the next.
    // The next read starts a new epoch and records its own duplicate.
    std::vector<SMEM> group(cache.duplicate_limit + 4, interval(fmi.sentinel_index));
    group[group.size() - 2].rid = group.back().rid = 1;
    check(fmi, group, 1);
    assert(cache.duplicate_count == 1);

    // Poison an epoch-one entry so a missing wrap clear would copy a guard.
    cache.epoch = UINT32_MAX;
    cache.row_epoch[0] = 1;
    cache.row[0] = 0;
    cache.slot[0] = 1;
    check(fmi, {interval(0)}, 1);
    assert(cache.epoch == 1 && cache.duplicate_count == 0);

    // The same row number can have different coordinates in another index.
    FMI_search other(argv[2]);
    other.load_index();
    int64_t shared_row = 0;
    while (shared_row < std::min(fmi.reference_seq_len, other.reference_seq_len) &&
           original(fmi, {interval(shared_row)}, 1) == original(other, {interval(shared_row)}, 1))
        ++shared_row;
    assert(shared_row < std::min(fmi.reference_seq_len, other.reference_seq_len));
    const std::vector<SMEM> repeated(30, interval(shared_row));
    check(fmi, repeated, 1);
    check(other, repeated, 1);
    check(fmi, repeated, 1);
    // More distinct rows than cache slots forces collisions and replacement;
    // repeating the list also checks that copy sources are original slots.
    std::vector<SMEM> collisions;
    for (int64_t i = 0; i < std::min<int64_t>(10000, fmi.reference_seq_len); ++i)
        collisions.push_back(interval(i));
    const auto first = collisions;
    collisions.insert(collisions.end(), first.begin(), first.end());
    check(fmi, collisions, 1);
    // Concurrent callers share the index but have independent row caches.
    std::vector<std::thread> threads;
    for (int i = 0; i < 4; ++i)
        threads.emplace_back([&fmi, i] { randomized(fmi, 12345 + i); });
    for (auto &thread : threads) thread.join();
    std::puts("PASS: every index row, bounded scratch, wide intervals, epoch wrap, two indexes, distinct 19/20/21 slots, collisions, counts, 4000 randomized calls");
}
