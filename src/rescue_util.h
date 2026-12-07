/* Helpers for the batched mate rescue (bwamem_pair.cpp).
 *
 * rescue_clip()    : the coordinate part of bns_fetch_seq() (swap, contig/strand
 *                    clipping, rid) without fetching any sequence.
 * rescue_get_seq() : bns_get_seq() writing into a caller buffer, decoding the
 *                    2-bit pac four bases at a time. Same output bytes.
 */
#ifndef RESCUE_UTIL_H
#define RESCUE_UTIL_H

#include <stdint.h>
#include <string.h>
#include <assert.h>
#include "bntseq.h"

static inline void rescue_clip(const bntseq_t *bns, int64_t *beg, int64_t mid,
                               int64_t *end, int *rid)
{
    int64_t far_beg, far_end;
    int is_rev;
    if (*end < *beg) *end ^= *beg, *beg ^= *end, *end ^= *beg; // if end is smaller, swap
    assert(*beg <= mid && mid < *end);
    *rid = bns_pos2rid(bns, bns_depos(bns, mid, &is_rev));
    far_beg = bns->anns[*rid].offset;
    far_end = far_beg + bns->anns[*rid].len;
    if (is_rev) { // flip to the reverse strand
        int64_t tmp = far_beg;
        far_beg = (bns->l_pac<<1) - far_end;
        far_end = (bns->l_pac<<1) - tmp;
    }
    *beg = *beg > far_beg? *beg : far_beg;
    *end = *end < far_end? *end : far_end;
}

struct rescue_pac_lut {
    uint32_t fwd[256], rev[256];
    rescue_pac_lut() {
        for (int c = 0; c < 256; ++c) {
            uint8_t f[4], r[4];
            for (int j = 0; j < 4; ++j) f[j] = (c >> (6 - 2*j)) & 3;
            for (int j = 0; j < 4; ++j) r[j] = 3 - f[3 - j];
            memcpy(&fwd[c], f, 4); memcpy(&rev[c], r, 4);
        }
    }
};

/* Equivalent to bns_get_seq(l_pac, pac, beg, end, &len) copied to dst.
 * Returns len (end - beg after normalisation, may be negative like bns_get_seq's
 * *len when beg > end after clipping), or INT64_MIN when the interval bridges
 * the forward/reverse boundary (bns_get_seq returns no sequence there). */
static inline int64_t rescue_get_seq(int64_t l_pac, const uint8_t *pac,
                                     int64_t beg, int64_t end, uint8_t *dst)
{
    static const rescue_pac_lut L;
    if (end < beg) end ^= beg, beg ^= end, end ^= beg;
    if (end > l_pac<<1) end = l_pac<<1;
    if (beg < 0) beg = 0;
    if (!(beg >= l_pac || end <= l_pac)) return INT64_MIN;
    int64_t len = end - beg, l = 0;
    if (beg >= l_pac) { // reverse strand: k = end_f, end_f-1, ..., beg_f+1, complemented
        int64_t k = (l_pac<<1) - 1 - beg;          // end_f
        int64_t kstop = (l_pac<<1) - 1 - end;      // beg_f (exclusive)
        for (; k > kstop && (k & 3) != 3; --k) dst[l++] = 3 - ((pac[k>>2] >> ((~k&3)<<1)) & 3);
        for (; k - 3 > kstop; k -= 4, l += 4) memcpy(dst + l, &L.rev[pac[k>>2]], 4);
        for (; k > kstop; --k) dst[l++] = 3 - ((pac[k>>2] >> ((~k&3)<<1)) & 3);
    } else { // forward strand
        int64_t k = beg;
        for (; k < end && (k & 3) != 0; ++k) dst[l++] = (pac[k>>2] >> ((~k&3)<<1)) & 3;
        for (; k + 4 <= end; k += 4, l += 4) memcpy(dst + l, &L.fwd[pac[k>>2]], 4);
        for (; k < end; ++k) dst[l++] = (pac[k>>2] >> ((~k&3)<<1)) & 3;
    }
    assert(l == (len > 0? len : 0));
    return len;
}

#endif
