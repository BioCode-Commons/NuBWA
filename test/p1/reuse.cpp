#include "mech_scratch.h"
#include <vector>
#include <memory>

uint64_t prof[10][112];
static uint32_t rng = 17;
static uint32_t next() { rng = rng * 1664525u + 1013904223u; return rng; }
static bool same(const SeqPair &a, const SeqPair &b) {
    return a.score == b.score && a.tle == b.tle && a.qle == b.qle &&
        a.gtle == b.gtle && a.gscore == b.gscore && a.max_off == b.max_off;
}
int main()
{
    mech_buffer buf;
    unsigned char *p = (unsigned char *)buf.reserve(31);
    for (int i = 0; i < 31; ++i) p[i] = i + 1;
    p = (unsigned char *)buf.reserve(97, 31);
    for (int i = 0; i < 31; ++i) if (p[i] != i + 1) return 1;
    if (buf.reserve(8) != p) return 2;

    int8_t mat[25];
    for (int i = 0; i < 5; ++i) for (int j = 0; j < 5; ++j)
        mat[i*5+j] = (i == 4 || j == 4) ? -1 : (i == j ? 2 : -4);
    const int counts[] = {1,31,32,33,63,64,65,127,128,129,0};
    int reverse8 = 0, reverse16 = 0;
    const int limits[] = {40,180,20,220};
    const int bands[] = {1,10,100};
    for (int bonus : {5, 13}) {
        BandedPairWiseSW reused(6, 1, 6, 1, 100, bonus, mat, 2, 4, 1);
        std::unique_ptr<kswv> mate;
        int refcap = 0, qcap = 0;
        for (int round = 0; round < 88; ++round) {
            int n = counts[round % 11];
            int limit = limits[round % 4];
            std::vector<uint8_t> ref((n+128)*256), query((n+128)*256);
            std::vector<SeqPair> original(n+128);
            int maxref = 1, maxquery = 1;
            for (int i = 0; i < n; ++i) {
                SeqPair &sp = original[i];
                sp.id = sp.regid = i; sp.idr = sp.idq = i*256;
                sp.len1 = 1 + next() % limit; sp.len2 = 1 + next() % limit;
                sp.h0 = 20 + next() % 80;
                maxref = std::max(maxref, sp.len1); maxquery = std::max(maxquery, sp.len2);
                for (int j = 0; j < sp.len1; ++j) ref[sp.idr+j] = next() % 5;
                for (int j = 0; j < sp.len2; ++j)
                    query[sp.idq+j] = j < sp.len1 && (next() % 3) ? ref[sp.idr+j] : next() % 5;
            }
            auto a = original, b = original;
            BandedPairWiseSW fresh(6, 1, 6, 1, 100, bonus, mat, 2, 4, 1);
            int band = bands[round % 3];
            reused.getScores16(a.data(), ref.data(), query.data(), n, 1, band);
            fresh.getScores16(b.data(), ref.data(), query.data(), n, 1, band);
            for (int i = 0; i < n; ++i) if (!same(a[i],b[i])) return 3;

            if (limit <= 100) {
                a = b = original;
                reused.getScores8(a.data(), ref.data(), query.data(), n, 1, band);
                fresh.getScores8(b.data(), ref.data(), query.data(), n, 1, band);
                for (int i = 0; i < n; ++i) if (!same(a[i], b[i])) return 6;
            }

            if (!mate || maxref > refcap || maxquery > qcap) {
                refcap = std::max(refcap, maxref); qcap = std::max(qcap, maxquery);
                mate.reset(new kswv(6, 1, 6, 1, 2, -4, 1, refcap, qcap));
            }
            kswv freshmate(6, 1, 6, 1, 2, -4, 1, maxref, maxquery);
            for (int bits : {16, 8}) {
                if (bits == 8 && limit > 100) continue;
                a = b = original;
                for (int i = 0; i < n; ++i) a[i].h0 = b[i].h0 = KSW_XSUBO | KSW_XSTART | 10;
                std::vector<kswr_t> x(n+128,g_defr), y(n+128,g_defr);
                if (bits == 16) {
                    mate->getScores16(a.data(), ref.data(), query.data(), x.data(), n, 1, 0);
                    freshmate.getScores16(b.data(), ref.data(), query.data(), y.data(), n, 1, 0);
                } else {
                    mate->getScores8(a.data(), ref.data(), query.data(), x.data(), n, 1, 0);
                    freshmate.getScores8(b.data(), ref.data(), query.data(), y.data(), n, 1, 0);
                }
                for (int i = 0; i < n; ++i) if (memcmp(&x[i],&y[i],sizeof(kswr_t))) return 4;
                // Mirror mate rescue: compact qualifying pairs, stop at the
                // forward score, and reverse the active query/reference prefixes.
                auto reversed_ref = ref, reversed_query = query;
                int count = 0;
                for (int i = 0; i < n; ++i) {
                    SeqPair sp = a[i];
                    const kswr_t &r = x[sp.regid];
                    if (r.score < (sp.h0 & 0xffff)) continue;
                    sp.h0 = KSW_XSTOP | r.score;
                    sp.len2 = r.qe + 1;
                    std::reverse(reversed_query.begin()+sp.idq, reversed_query.begin()+sp.idq+r.qe+1);
                    std::reverse(reversed_ref.begin()+sp.idr, reversed_ref.begin()+sp.idr+r.te+1);
                    a[count] = b[count] = sp;
                    ++count;
                }
                if (bits == 16) {
                    reverse16 += count;
                    mate->getScores16(a.data(), reversed_ref.data(), reversed_query.data(), x.data(), count, 1, 1);
                    freshmate.getScores16(b.data(), reversed_ref.data(), reversed_query.data(), y.data(), count, 1, 1);
                } else {
                    reverse8 += count;
                    mate->getScores8(a.data(), reversed_ref.data(), reversed_query.data(), x.data(), count, 1, 1);
                    freshmate.getScores8(b.data(), reversed_ref.data(), reversed_query.data(), y.data(), count, 1, 1);
                }
                for (int i = 0; i < n; ++i) if (memcmp(&x[i],&y[i],sizeof(kswr_t))) return 5;
            }
        }
    }
    if (!reverse8 || !reverse16) return 7;
    puts("PASS: scratch growth and reused/fresh 8/16-bit BSW + forward/reverse mate SW across changing sizes and SIMD tails");
    return 0;
}
