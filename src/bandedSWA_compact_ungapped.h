#pragma once

#include <memory>
#include "env_default.h"
#include <new>
#include "bandedSWA_lane_guard.h"

namespace {

constexpr int compact_word_chunk = 2 * SIMD_WIDTH16;
constexpr int compact_max_pairs = 65536;

struct CompactUngappedHit {
    int index;
    int best_score;
    int best_column;
    int final_score;
};

struct CompactUngappedScratch {
    std::unique_ptr<SeqPair[]> packed;
    std::unique_ptr<CompactUngappedHit[]> hits;
    int capacity = 0;

    bool reserve(int pairs)
    {
        if (pairs <= capacity) return true;
        const int next = std::min(compact_max_pairs, std::max(pairs, capacity * 2));
        std::unique_ptr<SeqPair[]> next_packed(new (std::nothrow) SeqPair[next + SIMD_WIDTH16 + PFD16]);
        std::unique_ptr<CompactUngappedHit[]> next_hits(new (std::nothrow) CompactUngappedHit[next]);
        if (!next_packed || !next_hits) return false;
        packed = std::move(next_packed);
        hits = std::move(next_hits);
        capacity = next;
        return true;
    }
};

bool compact_ungapped_enabled()
{
    static const bool enabled = [] {
        return env_default_on("BWAOPT_BSW_COMPACT_UNGAPPED");
    }();
    return enabled;
}

bool compact_ungapped_fresh_prefix(const SeqPair *pairs, int prefix)
{
    int max_ref = 0, max_query = 0, min_seed = 255;
    for (int i = 0; i < prefix; ++i) {
        const auto &pair = pairs[i];
        if (pair.len1 <= 0 || pair.len1 >= 32767 || pair.len2 <= 0 || pair.len2 > 254 ||
            pair.h0 <= 0 || pair.h0 > 255 - std::min(pair.len1, pair.len2))
            return false;
        max_ref = std::max(max_ref, pair.len1);
        max_query = std::max(max_query, pair.len2);
        min_seed = std::min(min_seed, pair.h0);
    }

    // One bound over the prefix applies to every original and packed pair.
    return max_ref + max_query + 510 < 32767 &&
        min_seed - 6 - (max_ref - 1) >= -32768 &&
        max_ref + 1 + 3 * (max_query + 1) <= MAX_SEQ_LEN16;
}

bool compact_ungapped_scalar(const SeqPair &pair, const uint8_t *ref, const uint8_t *query,
                             CompactUngappedHit &hit)
{
    int deficit = 0;
    int best_score = pair.h0, best_column = 0;
    for (int i = 0; i < pair.len2; ++i) {
        const unsigned r = ref[i], q = query[i];
        if (r > 4 || q > 4) return false;
        deficit += r == 4 || q == 4 ? 2 : r == q ? 0 : 5;
        if (deficit > 6) return false;
        const int score = pair.h0 + i + 1 - deficit;
        if (score > best_score) {
            best_score = score;
            best_column = i + 1;
        }
    }
    hit.best_score = best_score;
    hit.best_column = best_column;
    hit.final_score = pair.h0 + pair.len2 - deficit;
    return true;
}

#ifdef BWAOPT_BSW_COMPACT_UNGAPPED_VECTOR
#include "bandedSWA_compact_two_mismatch.h"

bool compact_two_mismatch_enabled()
{
    static const bool enabled = [] {
        return env_default_on("BWAOPT_BSW_COMPACT_TWO_MISMATCH");
    }();
    return enabled;
}

bool compact_two_mismatch_vector(const SeqPair &pair, const uint8_t *ref, const uint8_t *query,
                                 CompactUngappedHit &hit)
{
    DiagonalScore result;
    if (!certify_diagonal_extended(ref, query, pair.len1, pair.len2, pair.h0, result))
        return false;
    hit.best_score = result.score;
    hit.best_column = result.column;
    hit.final_score = result.terminal;
    return true;
}

__attribute__((target("popcnt")))
bool compact_ungapped_vector(const SeqPair &pair, const uint8_t *ref, const uint8_t *query,
                             CompactUngappedHit &hit)
{
    const __m512i ambiguity = _mm512_set1_epi8(4);
    int deficit = 0;
    int best_score = pair.h0, best_column = 0;
    for (int offset = 0; offset < pair.len2; offset += 64) {
        const int left = pair.len2 - offset;
        const __mmask64 present = left >= 64 ? ~uint64_t{0} : (uint64_t{1} << left) - 1;
        const __m512i r = _mm512_maskz_loadu_epi8(present, ref + offset);
        const __m512i q = _mm512_maskz_loadu_epi8(present, query + offset);
        const uint64_t ambiguous = _mm512_cmpeq_epi8_mask(r, ambiguity) | _mm512_cmpeq_epi8_mask(q, ambiguity);
        const uint64_t unequal = _mm512_cmpneq_epi8_mask(r, q) & ~ambiguous;
        uint64_t losses = ambiguous | unequal;
        const int added = 2 * __builtin_popcountll(ambiguous) + 5 * __builtin_popcountll(unequal);
        if (deficit + added > 6 || _mm512_cmpgt_epu8_mask(r, ambiguity) ||
            _mm512_cmpgt_epu8_mask(q, ambiguity))
            return false;
        // Scores rise by one between losses. Visit each pre-loss peak in order.
        while (losses) {
            const int lane = __builtin_ctzll(losses);
            const int column = offset + lane;
            const int score = pair.h0 + column - deficit;
            if (score > best_score) {
                best_score = score;
                best_column = column;
            }
            deficit += ambiguous & (uint64_t{1} << lane) ? 2 : 5;
            losses &= losses - 1;
        }
    }

    const int final = pair.h0 + pair.len2 - deficit;
    if (final > best_score) {
        best_score = final;
        best_column = pair.len2;
    }
    hit.best_score = best_score;
    hit.best_column = best_column;
    hit.final_score = final;
    return true;
}
#endif

void compact_ungapped_scatter(SeqPair &original, const SeqPair &result)
{
    original.score = result.score;
    original.tle = result.tle;
    original.gtle = result.gtle;
    original.qle = result.qle;
    original.gscore = result.gscore;
    original.max_off = result.max_off;
}

template<class Run>
bool compact_ungapped_word(SeqPair *pairs, const uint8_t *ref, const uint8_t *query,
                           int num_pairs, int band, const int *params, Run run)
{
    if (num_pairs < compact_word_chunk || num_pairs > compact_max_pairs || band <= 0 || band > 32767 ||
        !pair8_tail_default(params) || !pair8_geometry_enabled() || !pair8_row_endpoints_enabled() ||
        !pair8_fresh_fusion_enabled())
        return false;
    const int prefix = num_pairs - num_pairs % compact_word_chunk;
    if (!compact_ungapped_fresh_prefix(pairs, prefix)) return false;

    static thread_local CompactUngappedScratch scratch;
    if (!scratch.reserve(num_pairs)) return false;
    auto *const hits = scratch.hits.get();
    auto *const packed = scratch.packed.get();
#ifdef BWAOPT_BSW_COMPACT_UNGAPPED_VECTOR
    static const bool vector_supported =
        __builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("popcnt");
    const bool two_mismatch = vector_supported && compact_two_mismatch_enabled();
#endif
    int num_hits = 0;
    for (int i = 0; i < prefix; ++i) {
        const auto &pair = pairs[i];
        if (pair.h0 <= 6 || pair.len2 > pair.len1 || pair.h0 > 32767 - pair.len2) continue;
        auto &hit = hits[num_hits];
#ifdef BWAOPT_BSW_COMPACT_UNGAPPED_VECTOR
        const bool accepted = two_mismatch ?
            compact_two_mismatch_vector(pair, ref + pair.idr, query + pair.idq, hit) :
            vector_supported && pair.len2 >= 16 ?
            compact_ungapped_vector(pair, ref + pair.idr, query + pair.idq, hit) :
            compact_ungapped_scalar(pair, ref + pair.idr, query + pair.idq, hit);
#else
        const bool accepted = compact_ungapped_scalar(pair, ref + pair.idr, query + pair.idq, hit);
#endif
        if (accepted) {
            hit.index = i;
            ++num_hits;
        }
    }

    // Keep the original last group at the same lane offsets; the padding lanes
    // are canonicalized by the wrapper (packed) and below (original array).
    const int removed = num_hits - num_hits % compact_word_chunk;
    if (removed == 0) return false;
    // Preconditions of the lane certificate, checked above or here: default scoring
    // with end bonus 5 and z-drop 100 (pair8_tail_default), X evaluated at the
    // band of this call (each band try calls this function with its own w),
    // every prefix lane guarded, removed or kept. Left calls either keep the
    // stock schedule or are compacted under this guard, so a right task's h0
    // is stock's. Removing whole 64-lane chunks keeps the suffix groups.
    static_assert(compact_word_chunk % SIMD_WIDTH16 == 0, "the suffix must keep its groups");
    if (params[5] != 5 || params[4] < 1 || params[4] > 32767) return false;
    // Regrouping is exact only for lanes that pass the lane certificate: such a lane
    // has the same outputs in its packed group as in stock's group, and a
    // removed lane's stock outputs are the reference the certificates return.
    // The suffix keeps its groups. Any uncertified prefix lane keeps the
    // stock schedule for the whole call.
    static thread_local lane_x::LaneGuardScratch guard_scratch;
    for (int i = 0; i < prefix; ++i) {
        const auto &pair = pairs[i];
        if (!lane_x::lane_guard(16, band, params[4], pair.len1, pair.len2, pair.h0, ref + pair.idr,
                                query + pair.idq, guard_scratch))
            return false;
    }
    int next_hit = 0, kept = 0;
    for (int i = 0; i < num_pairs; ++i) {
        if (next_hit < removed && hits[next_hit].index == i) {
            ++next_hit;
        } else {
            std::memcpy(packed + kept, pairs + i, sizeof(SeqPair));
            ++kept;
        }
    }

    const int padding = (SIMD_WIDTH16 - num_pairs % SIMD_WIDTH16) % SIMD_WIDTH16;
    std::memcpy(packed + kept, pairs + num_pairs, padding * sizeof(SeqPair));
    for (int i = 0; i < PFD16; ++i) packed[kept + padding + i] = {};
    if (kept > 0) run(packed, kept);

    next_hit = 0;
    int next_result = 0;
    for (int i = 0; i < num_pairs; ++i) {
        auto &out = pairs[i];
        if (next_hit < removed && hits[next_hit].index == i) {
            const auto &hit = hits[next_hit++];
            out.score = hit.best_score;
            out.tle = out.qle = hit.best_column;
            out.gtle = out.len2;
            out.gscore = hit.final_score;
            out.max_off = 0;
        } else {
            compact_ungapped_scatter(out, packed[next_result++]);
        }
    }
    // Leave the original tail as the wrapper would have: the same descriptor
    // writes (canonical padding, as the reference) and the padding lanes' outputs.
    for (int i = 0; i < padding; ++i) {
        auto &out = pairs[num_pairs + i];
        out.id = num_pairs + i;
        out.len1 = out.len2 = 0;
        out.h0 = 0;
        out.idr = pairs[num_pairs - 1].idr;
        out.idq = pairs[num_pairs - 1].idq;
        compact_ungapped_scatter(out, packed[kept + i]);
    }
    bsw_compact_calls.fetch_add(1, std::memory_order_relaxed);
    if (padding) {
        bsw_compact_partial.fetch_add(1, std::memory_order_relaxed);
        bsw_compact_partial_try[bsw_band_try ? 1 : 0].fetch_add(1, std::memory_order_relaxed);
    }
    return true;
}

}  // namespace
