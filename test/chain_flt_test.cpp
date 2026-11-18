// Differential test of the production filter against the stock pairwise loop.
// Build from the repository root (TMPDIR must be inside the workspace):
//   taskset -c 158-161 nice -n 19 g++-15 -std=c++17 -O2 -g -mavx512bw \
//     -DENABLE_PREFETCH -DV17=1 -DMATE_SORT=0 -DSAIS=1 \
//     -ffunction-sections -fdata-sections -Isrc -Iext/safestringlib/include \
//     test/chain_flt_test.cpp -Wl,--gc-sections -lpthread -o "$TMPDIR/chain_flt_test"
//   taskset -c 158-161 nice -n 19 "$TMPDIR/chain_flt_test"
// For undefined-arithmetic checks, add -fsanitize=undefined -fno-sanitize-recover=undefined
// to the compile/link command and run the resulting binary on the same CPUs.
// Include the implementation so section GC can isolate it without alignment dependencies.
#include "../src/bwamem.cpp"
#include <algorithm>
#include <random>
#include <limits>

tprof_row tprof[LIM_R];

// Frozen reference from the base implementation. Keep the pairwise loop intact.
static int stock_chain_flt(const mem_opt_t *opt, int n_chn_, mem_chain_t *a_, int tid)
{
    int i, k, n_numc = 0;
    if (n_chn_ == 0) return 0; // no need to filter
    // compute the weight of each chain and drop chains with small weight
    for (i = k = 0; i < n_chn_; ++i)
    {
        mem_chain_t *c = &a_[i];
        c->first = -1; c->kept = 0;
        c->w = mem_chain_weight(c);
        if (c->w < opt->min_chain_weight)
        {
            if (c->m > SEEDS_PER_CHAIN) {
                tprof[PE11][tid] ++;
                free(c->seeds);
            }
            //free(c->seeds);
        }
        else a_[k++] = *c;
    }
    n_chn_ = k;
    // per-thread scratch, reused across reads (no allocation in steady state)
    static thread_local std::vector<std::pair<int, int> > range;
    static thread_local std::vector<flt_key_t> keys;
    static thread_local std::vector<mem_chain_t> sorted_tmp;
    static thread_local std::vector<int> chains_v, cbeg, cend;
    range.clear();
    std::pair<int, int> pr;
    int pseqid = a_[0].seqid;
    pr.first = 0;
    for (i=1; i<n_chn_; i++)
    {
        mem_chain_t *c =&a_[i];
        if (c->seqid != pseqid) {
            pr.second = i;
            range.push_back(pr);
            pr.first = i;
        }
        pseqid = c->seqid;
    }
    pr.second = i;
    range.push_back(pr);

    int ilag = 0;
    for (int l=0; l<range.size(); l++)
    {
        // this keeps int indices of the non-overlapping chains
        chains_v.clear();
        mem_chain_t *a =&a_[range[l].first];
        int n_chn = range[l].second - range[l].first;
        // original code block starts
        // sort by decreasing weight, same permutation as ks_introsort(mem_flt)
        if (keys.size() < (size_t) n_chn) { keys.resize(n_chn); sorted_tmp.resize(n_chn); }
        for (i = 0; i < n_chn; ++i) { keys[i].w = (int) a[i].w; keys[i].idx = i; }
        ksx::introsort((size_t) n_chn, keys.data(), [](const flt_key_t &x, const flt_key_t &y) { return x.w > y.w; });
        memcpy(sorted_tmp.data(), a, n_chn * sizeof(mem_chain_t));
        for (i = 0; i < n_chn; ++i) a[i] = sorted_tmp[keys[i].idx];

        if (cbeg.size() < (size_t) n_chn) { cbeg.resize(n_chn); cend.resize(n_chn); }
        for (i = 0; i < n_chn; ++i) { cbeg[i] = chn_beg(a[i]); cend[i] = chn_end(a[i]); }

        // pairwise chain comparisons
        a[0].kept = 3;
        chains_v.push_back(0);
        for (i = 1; i < n_chn; ++i)
        {
            int large_ovlp = 0;
            const int bi = cbeg[i], ei = cend[i];
            const int wi = (int) a[i].w;
            const size_t nch = chains_v.size();
            for (k = 0; k < (int) nch; ++k)
            {
                int j = chains_v[k];
                int b_max = cbeg[j] > bi? cbeg[j] : bi;
                int e_min = cend[j] < ei? cend[j] : ei;
                if (e_min > b_max && (!a[j].is_alt || a[i].is_alt)) { // have overlap; don't consider ovlp where the kept chain is ALT while the current chain is primary
                    int li = ei - bi;
                    int lj = cend[j] - cbeg[j];
                    int min_l = li < lj? li : lj;
                    if (e_min - b_max >= min_l * opt->mask_level && min_l < opt->max_chain_gap) { // significant overlap
                        large_ovlp = 1;
                        if (a[j].first < 0) a[j].first = i; // keep the first shadowed hit s.t. mapq can be more accurate
                        int wj = (int) a[j].w;
                        if (wi < wj * opt->drop_ratio && wj - wi >= opt->min_seed_len<<1)
                            break;
                    }
                }
            }
            if (k == (int) nch)
            {
                chains_v.push_back(i);
                a[i].kept = large_ovlp? 2 : 3;
            }
        }
        struct { size_t n; int *a; } chains = { chains_v.size(), chains_v.data() };
        for (i = 0; i < chains.n; ++i)
        {
            mem_chain_t *c = &a[chains.a[i]];
            if (c->first >= 0) a[c->first].kept = 1;
        }
        for (i = k = 0; i < n_chn; ++i) { // don't extend more than opt->max_chain_extend .kept=1/2 chains
            if (a[i].kept == 0 || a[i].kept == 3) continue;
            if (++k >= opt->max_chain_extend) break;
        }

        for (; i < n_chn; ++i)
            if (a[i].kept < 3) a[i].kept = 0;

        for (i = k = 0; i < n_chn; ++i)  // free discarded chains
        {
            mem_chain_t *c = &a[i];
            if (c->kept == 0)
            {
                if (c->m > SEEDS_PER_CHAIN) {
                    tprof[PE11][tid] ++;
                    free(c->seeds);
                }
                //free(c->seeds);
            }
            else a[k++ - ilag] = a[i];
        }
        // original code block ends
        ilag += n_chn - k;
        n_numc += k;
    }

    return n_numc;
}

static uint64_t cases = 0, chains = 0;
static void check(const mem_opt_t &opt, const std::vector<mem_chain_t> &input)
{
    auto actual = input, expected = input;
    int na = mem_chain_flt(&opt, (int)actual.size(), actual.data(), 0);
    int ne = stock_chain_flt(&opt, (int)expected.size(), expected.data(), 0);
    if (na != ne) {
        fprintf(stderr, "count mismatch case %lu: %d != %d\n", cases, na, ne);
        abort();
    }
    for (int i = 0; i < na; ++i) {
        const auto &a = actual[i], &e = expected[i];
        if (a.seqid != e.seqid || a.rid != e.rid || a.w != e.w ||
            a.kept != e.kept || a.first != e.first || a.is_alt != e.is_alt ||
            a.n != e.n || a.seeds != e.seeds) {
            fprintf(stderr, "chain mismatch case %lu index %d D=%g G=%d\n",
                    cases, i, opt.drop_ratio, opt.max_chain_gap);
            abort();
        }
    }
    ++cases;
    chains += input.size();
}

int main()
{
    // All test chains use borrowed seed storage, so neither arm frees it.
    std::mt19937 rng(0x61437);
    const float drops[] = {-1.0f, -0.1f, 0.0f, 0.1f, 0.5f, 0.9f, 1.0f, 1.5f,
                          std::numeric_limits<float>::infinity(),
                          std::numeric_limits<float>::quiet_NaN()};
    mem_opt_t opt = {};
    opt.min_seed_len = 19;
    opt.max_chain_extend = 50;
    opt.mask_level = 0.5f;
    check(opt, {});
    // Disjoint chains must never evaluate the stock overlap-only shift, even
    // when the weight comparison would pass. Keep the oracle defined under UBSan.
    mem_seed_t disjoint_seeds[2] = {};
    std::vector<mem_chain_t> disjoint(2);
    for (int j = 0; j < 2; ++j) {
        auto &s = disjoint_seeds[j];
        s.qbeg = j * 200; s.rbeg = 1000 + j * 200; s.len = j == 0? 100 : 50;
        auto &c = disjoint[j];
        c.n = 1; c.m = SEEDS_PER_CHAIN; c.seeds = &s; c.rid = j;
    }
    opt.drop_ratio = 0.9f; opt.max_chain_gap = 10000;
    for (int min_seed : {-1, INT_MIN, 0, INT_MAX / 2, INT_MAX / 2 + 1, INT_MAX}) {
        opt.min_seed_len = min_seed;
        check(opt, disjoint);
        auto actual = disjoint;
        int n = mem_chain_flt(&opt, (int)actual.size(), actual.data(), 0);
        if (n != 2 || actual[0].kept != 3 || actual[1].kept != 3 ||
            actual[0].first != -1 || actual[1].first != -1) abort();
    }
    opt.min_seed_len = 19;
    // A reversed interval can have an unrepresentable span even though the
    // endpoint and stock weight arithmetic are defined. No overlap uses it.
    mem_seed_t reversed_seeds[2] = {};
    reversed_seeds[0].qbeg = INT_MAX - 1; reversed_seeds[0].len = 1;
    reversed_seeds[0].rbeg = 1000;
    reversed_seeds[1].qbeg = INT_MIN; reversed_seeds[1].len = 1;
    reversed_seeds[1].rbeg = 1100;
    auto invalid = disjoint;
    invalid[1].n = 2; invalid[1].seeds = reversed_seeds;
    check(opt, invalid);
    // A negative beginning with a positive end also makes a hoisted span
    // overflow. The heavier ALT chain makes stock skip the overlap arithmetic.
    std::swap(reversed_seeds[0].qbeg, reversed_seeds[1].qbeg);
    invalid[0].is_alt = 1;
    check(opt, invalid);

    // Exhaust every ordering of a set with overlapping/nonoverlapping chains,
    // an ALT/primary mix, equal weights and stop-test boundary weights.
    std::vector<mem_seed_t> adversarial_seeds(6);
    std::vector<mem_chain_t> adversarial(6);
    const int starts[] = {0, 0, 10, 20, 500, 20};
    const int lengths[] = {151, 151, 113, 112, 50, 19};
    for (int j = 0; j < 6; ++j) {
        auto &s = adversarial_seeds[j];
        s.qbeg = starts[j]; s.rbeg = 1000 + starts[j]; s.len = lengths[j];
        auto &c = adversarial[j];
        c.seqid = 0; c.rid = j; c.n = 1; c.m = SEEDS_PER_CHAIN;
        c.seeds = &s; c.is_alt = j & 1;
    }
    do {
        for (float drop : drops) for (int gap : {50, 151, 10000}) {
            opt.drop_ratio = drop; opt.max_chain_gap = gap;
            check(opt, adversarial);
        }
    } while (std::next_permutation(adversarial.begin(), adversarial.end(),
                                  [](const mem_chain_t &a, const mem_chain_t &b) { return a.rid < b.rid; }));
    // Exercise reuse with growing/shrinking batches, dense overlaps, disjoint
    // intervals, nested chains, identical weights, and alternating ALT status.
    for (int iter = 0; iter < 2400; ++iter) {
        int n = iter % 100 == 0? 1024 : 1 + rng() % 160;
        int mode = iter % 6;
        std::vector<std::vector<mem_seed_t>> seeds(n);
        std::vector<mem_chain_t> input(n);
        for (int j = 0; j < n; ++j) {
            auto &c = input[j];
            int beg = mode == 0? j * 400 : mode == 1? 0 : rng() % 200;
            int len = mode == 2? 80 : 1 + rng() % 300;
            seeds[j].resize(1 + rng() % 4);
            for (size_t k = 0; k < seeds[j].size(); ++k) {
                auto &s = seeds[j][k];
                s.qbeg = beg + k * (len + 4);
                s.len = len;
                s.rbeg = 1000 + s.qbeg;
                s.score = len;
            }
            c.n = seeds[j].size(); c.m = SEEDS_PER_CHAIN;
            c.seeds = seeds[j].data(); c.rid = j;
            c.is_alt = mode == 3? 1 : mode == 4? 0 : (j & 1);
        }
        // Equal weights independent of overlap geometry.
        if (mode == 2) for (auto &c : input) c.n = 1;
        for (int permutation = 0; permutation < 3; ++permutation) {
            std::shuffle(input.begin(), input.end(), rng);
            // Contiguous groups also exercise index reset between reads.
            for (int j = 0; j < n; ++j) input[j].seqid = iter % 7 == 0? j / 13 : 0;
            for (float drop : drops) {
                opt.drop_ratio = drop;
                opt.max_chain_gap = iter % 3 == 0? 50 : iter % 3 == 1? 10000 : 1;
                opt.min_seed_len = iter % 5 == 0? 0 : 19;
                opt.max_chain_extend = iter % 4 == 0? 1 : 50;
                opt.mask_level = iter % 11 == 0? 0.0f : iter % 11 == 1? 1.0f : 0.5f;
                check(opt, input);
            }
        }
    }
    printf("PASS: %lu cases, %lu input chains; randomized permutations, overlaps, ties, ALT, D/G extremes\n",
           cases, chains);
}
