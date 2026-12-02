#pragma once

#include "bntseq.h"
#include <array>
#include <cstdint>

namespace contig_routing {

class Directory {
public:
    explicit Directory(const bntseq_t &ref, bool enabled) : ref_(ref) {
        if (!enabled || !ref.anns || ref.n_seqs < 8 || ref.n_seqs > UINT16_MAX || ref.l_pac <= 0 ||
            ref.l_pac > INT64_MAX / 2 || ref.anns[0].offset != 0)
            return;
        for (int i = 1; i < ref.n_seqs; ++i)
            if (ref.anns[i].offset <= ref.anns[i - 1].offset || ref.anns[i].offset >= ref.l_pac)
                return;

        const auto last = uint64_t(ref.l_pac - 1);
        while ((last >> shift_) >= page_.size()) ++shift_;
        int rid = 0;
        for (uint64_t i = 0; i <= (last >> shift_); ++i) {
            const auto base = int64_t(i << shift_);
            while (rid + 1 < ref.n_seqs && ref.anns[rid + 1].offset <= base) ++rid;
            page_[i] = static_cast<uint16_t>(rid);
        }
        limit_ = 2 * ref.l_pac;
        remember(0);
    }

    int hint() const { return hint_; }

    int interval(int64_t rb, int64_t re) {
        if (limit_ > 0 && rb >= 0 && rb <= re && rb < limit_ && re <= limit_) {
            const int64_t lf = ref_.l_pac;
            if (rb < lf && re > lf) return -2;
            const int64_t end = re - (rb < re);
            const bool reverse = rb >= lf;
            const int64_t lo = reverse ? limit_ - 1 - end : rb;
            const int64_t hi = reverse ? limit_ - 1 - rb : end;
            if (lo >= lower_ && hi < upper_) return hint_;

            const int rid = page_[uint64_t(lo) >> shift_];
            const int64_t upper = end_of(rid);
            if (hi < upper) {
                // The page entry was selected at a position <= lo, so lo is
                // at or above this contig's beginning. Both endpoints are in it.
                lower_ = ref_.anns[rid].offset;
                upper_ = upper;
                return hint_ = rid;
            }
        }

        const int result = bns_intv2rid_hint(&ref_, rb, re, &hint_);
        if (limit_ > 0) remember(hint_);
        return result;
    }

private:
    int64_t end_of(int rid) const {
        return rid + 1 < ref_.n_seqs ? ref_.anns[rid + 1].offset : ref_.l_pac;
    }

    void remember(int rid) {
        if (rid >= 0 && rid < ref_.n_seqs) {
            lower_ = ref_.anns[rid].offset;
            upper_ = end_of(rid);
        } else {
            lower_ = INT64_MAX;
            upper_ = 0;
        }
    }

    const bntseq_t &ref_;
    std::array<uint16_t, 512> page_;
    int64_t limit_ = 0;
    int64_t lower_ = INT64_MAX;
    int64_t upper_ = 0;
    unsigned shift_ = 0;
    int hint_ = 0;
};

} // namespace contig_routing
