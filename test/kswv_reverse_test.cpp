#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "kswv.h"

#if !__AVX512BW__
#error "This test exercises the AVX-512BW mate-rescue wrappers"
#endif

uint64_t prof[10][112];

static void expect(bool condition, const char *test)
{
    if (!condition) {
        std::fprintf(stderr, "failed: %s\n", test);
        std::exit(1);
    }
}

struct Batch {
    int bits;
    int count;
    std::vector<SeqPair> pairs;
    std::vector<uint8_t> ref{0};
    std::vector<uint8_t> query{0};
    std::vector<kswr_t> incoming;
    std::vector<kswr_t> expected;

    Batch(int bits, int count, int dummy_flags)
        : bits(bits), count(count), pairs(count + SIMD_WIDTH8),
          incoming(2 * count + 1, {77, 78, 79, -97, 81, -98, -99}), expected(incoming)
    {
        for (auto &p : pairs) p.h0 = dummy_flags;
    }

    void set_lane(int lane, const std::vector<uint8_t> &target, const std::vector<uint8_t> &q,
                  int flags, int incoming_score, int reverse_te, int reverse_qe)
    {
        SeqPair &p = pairs[lane];
        p.id = lane;
        p.regid = 2 * (count - lane) - 1;
        p.idr = ref.size();
        p.idq = query.size();
        p.len1 = target.size();
        p.len2 = q.size();
        p.h0 = flags;
        ref.insert(ref.end(), target.begin(), target.end());
        query.insert(query.end(), q.begin(), q.end());
        auto &initial = incoming[p.regid];
        initial.score = incoming_score;
        auto &want = expected[p.regid];
        want = initial;
        if (reverse_qe >= 0) {
            want.tb = want.te - reverse_te;
            want.qb = want.qe - reverse_qe;
        }
    }

    std::vector<kswr_t> run(kswv &kernel, int phase)
    {
        auto output = incoming;
        if (bits == 8)
            kernel.getScores8(pairs.data(), ref.data(), query.data(), output.data(), count, 1, phase);
        else
            kernel.getScores16(pairs.data(), ref.data(), query.data(), output.data(), count, 1, phase);
        return output;
    }

    static bool same(const std::vector<kswr_t> &a, const std::vector<kswr_t> &b)
    {
        return a.size() == b.size() &&
               std::memcmp(a.data(), b.data(), a.size() * sizeof(kswr_t)) == 0;
    }
};

static void test_stops(kswv &kernel, int bits, int count, int flags, bool empty, int phase = 1)
{
    Batch batch(bits, count, flags);
    for (int lane = 0; lane < count; ++lane) {
        if (empty && lane == count - 1) {
            batch.set_lane(lane, {}, {}, KSW_XSUBO | 13, 0, -1, 0);
            continue;
        }
        const int delay = lane % 8;
        const int stop_score = 1 + lane % 4;
        const bool nonstopping = empty && lane == count / 2;
        const int qlen = 15 + lane % 3;
        std::vector<uint8_t> target(127 + (lane % 3), 1);
        const int run = nonstopping ? stop_score : 12;
        std::fill_n(target.begin() + delay, run, 0);
        batch.set_lane(lane, target, std::vector<uint8_t>(qlen, 0),
                       KSW_XSTOP | KSW_XSUBO | (nonstopping ? stop_score + 1 : stop_score),
                       stop_score, delay + stop_score - 1, stop_score - 1);
    }
    expect(Batch::same(batch.run(kernel, phase), batch.expected),
           "real count, physical padding, first stop, tie or regid");
}

static void test_zero(kswv &kernel, int bits)
{
    for (bool empty_target : {false, true}) {
        Batch batch(bits, 1, KSW_XSUBO | 11);
        auto target = empty_target ? std::vector<uint8_t>{} : std::vector<uint8_t>{4};
        batch.set_lane(0, target, {}, KSW_XSTOP, 0, -1, 0);
        expect(Batch::same(batch.run(kernel, 1), batch.expected), "zero score and empty dimensions");
    }
}

static void test_wide()
{
    kswv kernel(6, 1, 6, 1, 1, -4, 1, 32768, 32768);
    for (int bits : {8, 16}) {
        Batch batch(bits, 1, 0);
        batch.set_lane(0, std::vector<uint8_t>(32768, 0), {0}, KSW_XSTOP, 0, -1, 0);
        expect(Batch::same(batch.run(kernel, 1), batch.expected), "wide reference legacy shape");
    }
    Batch batch(16, 1, 0);
    batch.set_lane(0, {0}, std::vector<uint8_t>(32766, 0), KSW_XSTOP, 0, -1, 0);
    expect(Batch::same(batch.run(kernel, 1), batch.expected), "wide query quantum legacy shape");
}

static void test_saturation(kswv &kernel)
{
    Batch batch(8, 63, KSW_XSUBO | 9);
    for (int lane = 0; lane < batch.count - 1; ++lane) {
        batch.set_lane(lane, std::vector<uint8_t>(260, 0), {0, 0, 0},
                       KSW_XSTOP | 2, 2, 1, 1);
    }
    batch.set_lane(batch.count - 1, std::vector<uint8_t>(260, 0), std::vector<uint8_t>(255, 0),
                   KSW_XSTOP | 251, 251, 250, 250);
#ifdef BWAOPT_EXPERIMENTAL
    const uint64_t previous = kernel.exactReruns8;
#endif
    expect(Batch::same(batch.run(kernel, 1), batch.expected), "reverse byte ceiling");
#ifdef BWAOPT_EXPERIMENTAL
    expect(kernel.exactReruns8 == previous + 1, "exact rerun on processed ceiling");
#endif
    const auto output = batch.run(kernel, 0);
    expect(output[batch.pairs[batch.count - 1].regid].score == 255, "forward saturation sentinel");
}

static void test_dirty_forward(kswv &dirty, int bits)
{
    Batch batch(bits, 65, 0);
    for (int lane = 0; lane < batch.count; ++lane) {
        std::vector<uint8_t> target(125, 1);
        std::fill_n(target.begin() + 3, 5, 0);
        std::fill_n(target.begin() + 95, 3, 0);
        batch.set_lane(lane, target, std::vector<uint8_t>(16, 0), KSW_XSUBO | 1, 0, -1, -1);
    }
    kswv fresh(6, 1, 6, 1, 1, -4, 1, 1024, 512);
    const auto want = batch.run(fresh, 0);
    expect(want[1].score == 5 && want[1].score2 == 3 && want[1].te2 == 97,
           "forward fixture exercises secondary scoring");
    expect(Batch::same(batch.run(dirty, 0), want), "forward after shared byte and word scratch reuse");
}

static Batch lazy_forward_batch(int count, int query_length)
{
    constexpr int flags = KSW_XBYTE | KSW_XSTART | KSW_XSUBO | 1;
    Batch batch(8, count, 0);
    for (int lane = 0; lane < count; ++lane) {
        std::vector<uint8_t> target(131 + lane % 4, 1);
        std::fill_n(target.begin() + 3 + lane % 4, 8 + lane % 4, 0);
        std::fill_n(target.begin() + 95, 3, 0);
        batch.set_lane(lane, target, std::vector<uint8_t>(query_length, 0), flags, 0, -1, -1);
    }
    return batch;
}

static void test_forward_reverse_forward(kswv &kernel)
{
    kswv fresh(6, 1, 6, 1, 1, -4, 1, 1024, 512);
    Batch forward = lazy_forward_batch(65, 16);
    const auto first = forward.run(kernel, 0);
    expect(Batch::same(first, forward.run(fresh, 0)), "eligible forward before reverse");

    Batch reverse = forward;
    for (int lane = 0; lane < forward.count; ++lane) {
        auto &p = reverse.pairs[lane];
        const auto &f = first[p.regid];
        expect(f.score == 8 + lane % 4 && f.te == 10 + 2 * (lane % 4) &&
               f.qe == f.score - 1, "fixture forward endpoints");
        auto target = reverse.ref.begin() + p.idr;
        auto query = reverse.query.begin() + p.idq;
        std::reverse(target, target + f.te + 1);
        std::reverse(query, query + f.qe + 1);
        const int reverse_end = f.score - 1;
        p.h0 = KSW_XSTOP | f.score;
        p.len2 = f.qe + 1;
        reverse.incoming[p.regid] = f;
        reverse.expected[p.regid] = f;
        reverse.expected[p.regid].tb = f.te - reverse_end;
        reverse.expected[p.regid].qb = f.qe - reverse_end;
    }
    expect(Batch::same(reverse.run(kernel, 1), reverse.expected), "in-place producer prefixes after lazy forward");

    Batch after = lazy_forward_batch(7, 31);
    expect(Batch::same(after.run(kernel, 0), after.run(fresh, 0)),
           "eligible forward with different query quantum after reverse");
}

int main()
{
    kswv standard(6, 1, 6, 1, 1, -4, 1, 1024, 512);
    kswv exact(128, 1, 6, 1, 1, -4, 1, 1024, 512);
    for (int bits : {8, 16}) {
        test_zero(standard, bits);
        const int width = bits == 8 ? SIMD_WIDTH8 : SIMD_WIDTH16;
        for (int count : {0, 1, width - 1, width, width + 1}) {
            for (int flags : {0, KSW_XSTOP, KSW_XSTOP | KSW_XSUBO | 0xffff}) {
                test_stops(standard, bits, count, flags, false);
                test_stops(standard, bits, count, flags, true);
            }
        }
        test_stops(standard, bits, width - 1, 0, true, 2);
    }
    test_stops(exact, 8, 63, 0, true);
    test_saturation(standard);
    test_forward_reverse_forward(standard);
    test_dirty_forward(standard, 16);
    test_dirty_forward(standard, 8);
    test_wide();
    std::puts("AVX-512BW phase-1 exit, endpoint, narrow/wide, saturation and dirty phase-0 fixtures pass");
}
