#include "bwamem.h"
#include "mech_scratch.h"
#include <cassert>
#include <cstring>
#include <vector>
#include <string>

uint64_t proc_freq, prof[LIM_R];
tprof_row tprof[LIM_R];

struct Cache {
    mem_cache m = {};
    explicit Cache(int64_t capacity) {
        m.wsize_buf_ref[0] = m.wsize_buf_qer[0] = capacity;
        for (uint8_t **p : {&m.seqBufLeftRef[0], &m.seqBufRightRef[0], &m.seqBufLeftQer[0], &m.seqBufRightQer[0]}) {
            *p = (uint8_t *)_mm_malloc(capacity + MAX_LINE_LEN, 64);
            std::memset(*p, 0, capacity + MAX_LINE_LEN);
        }
        m.wsize[0] = BATCH_SIZE * SEEDS_PER_READ;
        for (SeqPair **p : {&m.seqPairArrayAux[0], &m.seqPairArrayLeft128[0], &m.seqPairArrayRight128[0]})
            *p = (SeqPair *)calloc(m.wsize[0] + MAX_LINE_LEN, sizeof(SeqPair));
        m.lim[0] = (int32_t *)calloc(BATCH_SIZE + 32, sizeof(int32_t));
        m.scratch[0] = new mech_scratch;
    }
    ~Cache() {
        for (auto p : {m.seqBufLeftRef[0], m.seqBufRightRef[0], m.seqBufLeftQer[0], m.seqBufRightQer[0]}) _mm_free(p);
        free(m.seqPairArrayAux[0]); free(m.seqPairArrayLeft128[0]); free(m.seqPairArrayRight128[0]);
        free(m.lim[0]); delete m.scratch[0]; bsw_cache_free(m.bsw[0]);
    }
};

static std::vector<mem_alnreg_t> extend(Cache &cache, mem_opt_t *opt, bntseq_t *bns,
                                      std::vector<uint8_t> &ref, const std::vector<int> &lengths)
{
    const int n = lengths.size();
    std::vector<bseq1_t> reads(n);
    std::vector<std::string> queries(n);
    std::vector<mem_seed_t> seeds(n);
    std::vector<mem_chain_t> chains(n);
    std::vector<mem_chain_v> cv(n);
    std::vector<mem_alnreg_v> av(n);
    for (int i = 0; i < n; ++i) {
        int64_t base = i & 1 ? 2 * bns->l_pac - 10000 - i * 1000 : 2000 + i * 1000;
        const int len = lengths[i], qbeg = i % 3 == 1 ? 13 : len / 2;
        queries[i].assign((char *)&ref[base], len);
        reads[i].l_seq = len; reads[i].seq = &queries[i][0];
        seeds[i].qbeg = qbeg; seeds[i].rbeg = base + qbeg;
        seeds[i].len = seeds[i].score = 20;
        chains[i].n = chains[i].m = 1; chains[i].seeds = &seeds[i];
        chains[i].rid = 0; chains[i].seqid = i; chains[i].kept = 3;
        chains[i].pos = seeds[i].rbeg;
        cv[i].n = cv[i].m = 1; cv[i].a = &chains[i];
    }
    mem_chain2aln_across_reads_V2(opt, bns, nullptr, reads.data(), n, cv.data(), av.data(), &cache.m, ref.data(), 0);
    std::vector<mem_alnreg_t> result;
    for (auto &v : av) {
        assert(v.n == 1);
        v.a[0].c = nullptr; result.push_back(v.a[0]); free(v.a);
    }
    return result;
}

int main()
{
    const int ref_len = 100000;
    bntann1_t ann = {}; ann.len = ref_len;
    bntseq_t bns = {}; bns.l_pac = ref_len; bns.n_seqs = 1; bns.anns = &ann;
    std::vector<uint8_t> ref(2 * ref_len), pac(ref_len / 4 + 1);
    uint32_t random = 19;
    for (int i = 0; i < ref_len; ++i) {
        random = random * 1664525u + 1013904223u;
        ref[i] = random >> 30; ref[2 * ref_len - i - 1] = 3 - ref[i];
        pac[i >> 2] |= ref[i] << ((3 - (i & 3)) * 2);
    }
    mem_opt_t *opt = mem_opt_init();
    {
        Cache small(64), large(1 << 20);
        for (auto lengths : {std::vector<int>{400, 700, 151}, std::vector<int>{900, 1500, 500}, std::vector<int>{80}}) {
            auto a = extend(small, opt, &bns, ref, lengths), b = extend(large, opt, &bns, ref, lengths);
            assert(a.size() == b.size() && !memcmp(a.data(), b.data(), a.size() * sizeof(mem_alnreg_t)));
        }
        assert(small.m.wsize_buf_ref[0] > 128 && small.m.wsize_buf_qer[0] > 128);
    }
    {
        Cache small(64), large(1 << 20);
        int64_t count[2] = {}; int32_t groups[2] = {}, max_ref[2] = {}, max_query[2] = {};
        Cache *caches[] = {&small, &large};
        for (int direction = 0; direction < 4; ++direction) {
            mem_pestat_t pes[4] = {};
            for (auto &p : pes) p.failed = 1;
            pes[direction].failed = 0; pes[direction].low = 200; pes[direction].high = 1200 + direction * 700;
            const int len = 400 + direction * 300;
            for (int k = 0; k < 2; ++k) {
                std::string query((char *)&ref[20000], len);
                bseq1_t seqs[2] = {};
                for (auto &s : seqs) { s.l_seq = len; s.seq = &query[0]; }
                mem_alnreg_t anchor = {}; anchor.rid = 0; anchor.rb = 20000; anchor.re = 20000 + len;
                anchor.qe = len; anchor.score = len; anchor.secondary = -1;
                mem_alnreg_v av[2] = {}; av[0].n = av[0].m = 1; av[0].a = &anchor;
                mem_sam_pe_batch_pre(opt, &bns, pac.data(), pes, direction, seqs, av,
                                    &caches[k]->m, count[k], groups[k], max_ref[k], max_query[k], 0);
            }
            assert(count[0] == direction + 1 && count[0] == count[1]);
            assert(groups[0] == groups[1] && max_ref[0] == max_ref[1] && max_query[0] == max_query[1]);
            assert(!memcmp(small.m.seqPairArrayLeft128[0], large.m.seqPairArrayLeft128[0], count[0] * sizeof(SeqPair)));
            assert(!memcmp(small.m.seqPairArrayAux[0], large.m.seqPairArrayAux[0], groups[0] * sizeof(int32_t)));
            auto last = small.m.seqPairArrayLeft128[0][count[0] - 1];
            assert(!memcmp(small.m.seqBufLeftRef[0], large.m.seqBufLeftRef[0], last.idr + last.len1));
            assert(!memcmp(small.m.seqBufLeftQer[0], large.m.seqBufLeftQer[0], last.idq + last.len2));
        }
        assert(small.m.wsize_buf_ref[0] > 128 && small.m.wsize_buf_qer[0] > 128);
    }
    free(opt);
    puts("PASS: extension regions and all four mate-rescue orientations match large buffers after repeated growth");
}
