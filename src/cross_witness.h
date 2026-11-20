#ifndef BWAOPT_CROSS_WITNESS_H
#define BWAOPT_CROSS_WITNESS_H

#include "FMI_search.h"
#include "cross_witness_reference.h"
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>
#include <vector>

// Experimental layouts and variable slot counts keep the inherited routes.
#if defined(BWAOPT_CROSS_WITNESS_PILOT) && defined(__AVX512BW__) && defined(BWAOPT_TEXT_SA_INDEX) && \
    defined(BWAOPT_REPEAT_PREFIX) && defined(BWAOPT_PASS3_TABLE) && !defined(BWAOPT_EXPERIMENTAL) && \
    !defined(SMEM_STATS) && !defined(BWAOPT_SMEM_DEBUG_LAYOUT)
#define BWAOPT_HAVE_CROSS_WITNESS 1
#else
#define BWAOPT_HAVE_CROSS_WITNESS 0
#endif

#if BWAOPT_HAVE_CROSS_WITNESS
namespace cross_witness {

constexpr unsigned max_reads = 512;
constexpr size_t max_spans = 16384;

struct Span {
    int64_t position;
    int32_t previous;
    uint16_t begin, end;
};

struct Block {
    FMI_search *owner = nullptr;
    const bseq1_t *reads = nullptr;
    const Reference *reference = nullptr;
    unsigned nreads = 0;
    std::array<int32_t, max_reads> heads, cursor;
    std::vector<Span> spans;
    SMEM (*reconstruct)(FMI_search *, const uint8_t *, SMEM) = nullptr;
#ifdef BWAOPT_CROSS_WITNESS_TRACE
    uint64_t recorded = 0, p1_tries = 0, p1_full = 0, p2_reused = 0, p3_tags = 0, sal_direct = 0, repairs = 0;
#endif

    bool begin(FMI_search *fmi, const bseq1_t *input, unsigned n, const Reference *view)
    {
        try {
            if (spans.capacity() < max_spans) spans.reserve(max_spans);
        } catch (const std::bad_alloc &) {
            return false;
        }
        owner = fmi;
        reads = input;
        reference = view;
        nreads = n;
        std::fill_n(heads.begin(), n, -1);
        std::fill_n(cursor.begin(), n, -1);
        spans.clear();
        reconstruct = nullptr;
#ifdef BWAOPT_CROSS_WITNESS_TRACE
        recorded = p1_tries = p1_full = p2_reused = p3_tags = sal_direct = repairs = 0;
#endif
        return true;
    }

    void remember(const SMEM &parent, uint64_t pos)
    {
        if (spans.size() == max_spans || parent.rid >= nreads || parent.m > parent.n || parent.n >= 255)
            return;
        const int head = heads[parent.rid];
        for (int i = head; i != -1; i = spans[i].previous)
            if (spans[i].begin == parent.m && spans[i].end == parent.n)
                return;
        const int i = static_cast<int>(spans.size());
        spans.push_back({int64_t(pos), head, uint16_t(parent.m), uint16_t(parent.n)});
        heads[parent.rid] = cursor[parent.rid] = i;
#ifdef BWAOPT_CROSS_WITNESS_TRACE
        ++recorded;
#endif
    }

    int64_t exact_parent(const SMEM &seed) const
    {
        if (seed.rid >= nreads || seed.s != 1 || seed.n - seed.m + 1 < 28) return -1;
        for (int i = heads[seed.rid]; i != -1; i = spans[i].previous) {
            const auto &span = spans[i];
            if (span.begin == seed.m && span.end == seed.n) return span.position;
        }
        return -1;
    }

    template<class Certificate>
    int64_t certify(int rid, int x, Certificate certificate)
    {
        int i = cursor[rid];
        while (i >= 0 && spans[i].end < x + 19) i = spans[i].previous;
        cursor[rid] = i;
        for (; i >= 0; i = spans[i].previous) {
            const Span &span = spans[i];
            if (span.begin <= x && x + 19 <= span.end) {
                const int64_t p = span.position + x - span.begin;
                if (certificate(uint64_t(p))) return p;
            }
        }
        return -1;
    }
};
inline thread_local Block *block = nullptr;

class Scope {
    Block *saved_;
    bool finished_ = false;
public:
    Scope(FMI_search *fmi, const bseq1_t *reads, int n, bool eligible) : saved_(block)
    {
        block = nullptr;
        if (!eligible || n <= 0 || unsigned(n) > max_reads) return;
        const auto *view = reference(fmi);
        if (!view) return;
#ifdef BWAOPT_CROSS_WITNESS_TRACE
        if (std::getenv("BWAOPT_CROSS_WITNESS_TEST_RESERVE_FAIL")) return;
#endif
        for (int i = 0; i < n; ++i)
            if (reads[i].l_seq < 0 || reads[i].l_seq > 255) return;
        static thread_local Block scratch;
        if (!saved_ && scratch.begin(fmi, reads, n, view)) block = &scratch;
    }

    Scope(const Scope &) = delete;
    Scope &operator=(const Scope &) = delete;

    ~Scope() { finish(); }

    void finish()
    {
        if (finished_) return;
        finished_ = true;
#ifdef BWAOPT_CROSS_WITNESS_TRACE
        if (block) std::fprintf(stderr,
            "[CROSS-WITNESS] active read0=%d reads=%u witnesses=%lu probes=%lu full=%lu p2=%lu p3=%lu sal=%lu repairs=%lu\n",
            block->reads[0].id, block->nreads, block->recorded, block->p1_tries, block->p1_full,
            block->p2_reused, block->p3_tags, block->sal_direct, block->repairs);
#endif
        block = saved_;
    }
};

inline bool tagged(const SMEM &seed)
{
    return seed.s == 1 && (seed.k < 0 || seed.l < 0);
}

inline int64_t position(const SMEM &seed)
{
    return seed.k < 0 ? -(seed.k + 1) : -(seed.l + 1);
}

inline int64_t known(const SMEM &seed)
{
    return tagged(seed) ? position(seed) : block->exact_parent(seed);
}

inline bool exact_read(const uint8_t *query, const uint8_t *text, unsigned length)
{
    constexpr uint64_t high = 0xfcfcfcfcfcfcfcfcULL;
    while (length >= 8) {
        uint64_t q, t;
        std::memcpy(&q, query, 8);
        std::memcpy(&t, text, 8);
        if ((q ^ t) || (q & high)) return false;
        query += 8;
        text += 8;
        length -= 8;
    }
    while (length--) {
        const uint8_t q = *query++;
        if (q >= 4 || q != *text++) return false;
    }
    return true;
}

inline SMEM numeric(SMEM seed)
{
    if (!tagged(seed)) return seed;
    if (!block || !block->reconstruct) std::abort();
#ifdef BWAOPT_CROSS_WITNESS_TRACE
    ++block->repairs;
#endif
    const auto *query = reinterpret_cast<const uint8_t *>(block->reads[seed.rid].seq);
    return block->reconstruct(block->owner, query, seed);
}

inline void materialize(SMEM *seeds, int64_t count)
{
    for (int64_t i = 0; i < count; ++i)
        if (tagged(seeds[i])) seeds[i] = numeric(seeds[i]);
}

} // namespace cross_witness

#ifdef BWAOPT_CROSS_WITNESS_TRACE
#define CROSS_WITNESS_COUNT(state, field) (++(state)->field)
#else
#define CROSS_WITNESS_COUNT(state, field) ((void)0)
#endif
#endif
#endif
