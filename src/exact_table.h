#pragma once

// Exact-read table (BWAOPT_EXACT_TABLE=<file>): one byte per reference
// position and strand, built offline by tools/exact_table. For a read of the
// table's length that equals the reference at that position and strand, the
// byte is the runner-up score (XS) of stock's single-end alignment when that
// alignment is the read's own full-length exact match with MAPQ 60 and no
// other record, and every extension lane of the read passed the
// lane-independence certificate; otherwise 255.
//
// The file holds 2 * l_pac bytes, forward then reverse for each position, in
// the index's contig order. <file>.meta lists "read_length=N" and one
// "contig=NAME LENGTH" line per contig, which must match the index.
//
// A table that cannot be used (missing or unreadable, built for another
// reference, index or option set) is not an error: the run logs one line and
// aligns every read in the ordinary way, which gives the same output.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <atomic>
#include <mutex>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <unordered_set>
#include <vector>
#include "bntseq.h"
#include "bwamem.h"
#include "exact_minindex.h"
#include "index_memory.h"
#include <immintrin.h>

namespace exact_table {

// Every option that the builder's single-end run and the SAM-stage argument
// depend on, except the paired-end flag, threads and batch size. The table is
// used only when the run's fingerprint equals the builder's.
inline std::string options_fingerprint(const mem_opt_t *opt)
{
    char buf[1024];
    snprintf(buf, sizeof buf,
             "a=%d,b=%d,o_del=%d,e_del=%d,o_ins=%d,e_ins=%d,pen_clip5=%d,pen_clip3=%d,w=%d,zdrop=%d,"
             "max_mem_intv=%llu,T=%d,flag=%d,min_seed_len=%d,min_chain_weight=%d,max_chain_extend=%d,"
             "split_factor=%a,split_width=%d,max_occ=%d,max_chain_gap=%d,mask_level=%a,drop_ratio=%a,"
             "XA_drop_ratio=%a,mask_level_redun=%a,mapQ_coef_len=%a,mapQ_coef_fac=%d,max_XA_hits=%d,"
             "max_XA_hits_alt=%d,mat=",
             opt->a, opt->b, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, opt->pen_clip5, opt->pen_clip3,
             opt->w, opt->zdrop, (unsigned long long)opt->max_mem_intv, opt->T, opt->flag & ~MEM_F_PE,
             opt->min_seed_len, opt->min_chain_weight, opt->max_chain_extend, (double)opt->split_factor,
             opt->split_width, opt->max_occ, opt->max_chain_gap, (double)opt->mask_level,
             (double)opt->drop_ratio, (double)opt->XA_drop_ratio, (double)opt->mask_level_redun,
             (double)opt->mapQ_coef_len, opt->mapQ_coef_fac, opt->max_XA_hits, opt->max_XA_hits_alt);
    std::string fp(buf);
    for (int i = 0; i < 25; ++i) fp += std::to_string(opt->mat[i]) + (i < 24 ? ":" : "");
    return fp;
}

using exact_minindex::pac_hash;

struct Table {
    const uint8_t *bytes = nullptr;
    int64_t l_pac = 0;
    int length = 0;
    std::string options;   // the builder's options fingerprint
};

// Whether the fast path can still run: 0 before the table is loaded, 1 while
// it is loaded and usable, 2 once it is known to be unused (no table, a
// mismatch, or options it was not built for). The index is kept until
// teardown only while this is not 2 (FMI_search::release_checkpoints).
inline std::atomic<int> &state()
{
    static std::atomic<int> s{0};
    return s;
}

inline Table unused(const char *path, const char *why)
{
    fprintf(stderr, "[exact-table] not used: %s: %s\n", path, why);
    state().store(2);
    return Table();
}

// <file>.meta must hold read_length, options, pac_hash, alt=0 and one contig
// line per index contig; they must match the index, and the index must have
// no ALT contigs. The table is opened before its .meta is read and must still
// be the file at its path afterwards: `exact_table assemble` removes the old
// .meta before it replaces a table and publishes the new .meta last, so a run
// that starts while a table is replaced uses either the old pair or the new
// one, or none.
inline Table load(const bntseq_t *bns, const uint8_t *pac)
{
    Table t;
    const char *path = getenv("BWAOPT_EXACT_TABLE");
    if (!path || !*path || !strcmp(path, "0")) { state().store(2); return t; }
    const int fd = open(path, O_RDONLY);
    struct stat st;
    const bool opened = fd >= 0 && fstat(fd, &st) == 0;
    const auto refuse = [&](const char *why) {
        if (fd >= 0) close(fd);
        return unused(path, why);
    };
    const std::string meta_path = std::string(path) + ".meta";
    FILE *meta = fopen(meta_path.c_str(), "r");
    if (!meta) return refuse("cannot open its .meta file");
    static char line[1 << 16];
    int length = 0, contig = 0;
    bool ok = true, alt_ok = false;
    std::string options, hash;
    while (fgets(line, sizeof line, meta)) {
        line[strcspn(line, "\n")] = 0;
        char name[4000];
        long long len;
        if (sscanf(line, "read_length=%d", &length) == 1) continue;
        if (!strncmp(line, "options=", 8)) { options = line + 8; continue; }
        if (!strncmp(line, "pac_hash=", 9)) { hash = line + 9; continue; }
        if (!strcmp(line, "alt=0")) { alt_ok = true; continue; }
        if (sscanf(line, "contig=%3999s %lld", name, &len) == 2) {
            ok = ok && contig < bns->n_seqs && strcmp(name, bns->anns[contig].name) == 0 &&
                 len == bns->anns[contig].len;
            ++contig;
        }
    }
    fclose(meta);
    for (int i = 0; i < bns->n_seqs; ++i) ok = ok && !bns->anns[i].is_alt;
    if (!ok || !alt_ok || contig != bns->n_seqs || length <= 0 || options.empty())
        return refuse("its .meta does not match the index");
    if (hash != pac_hash(pac, bns->l_pac))
        return refuse("built from different reference bases");
    for (int i = 1; i < bns->n_seqs; ++i)
        if (bns->anns[i].offset != bns->anns[i - 1].offset + bns->anns[i - 1].len)
            return refuse("index contigs are not contiguous");
    if (!opened || st.st_size != 2 * bns->l_pac) return refuse("missing or not 2 x l_pac bytes");
    // Test hook: BWAOPT_EXACT_TABLE_REPLACE_TEST=FILE renames FILE onto the table here.
    if (const char *e = getenv("BWAOPT_EXACT_TABLE_REPLACE_TEST"); e && *e && rename(e, path) != 0)
        return refuse("the replacement test hook failed");
    struct stat now;
    if (stat(path, &now) != 0 || now.st_dev != st.st_dev || now.st_ino != st.st_ino)
        return refuse("it was replaced while it was loaded");
    // Shared and advised for huge pages: lookups fault it in 2 MiB at a time where the page cache allows.
    const auto map = index_shared::map(fd, 0, size_t(st.st_size), index_shared::huge_advice());
    close(fd);
    if (!map.data) return unused(path, "cannot map it");
    t.bytes = map.data;
    t.l_pac = bns->l_pac;
    t.length = length;
    t.options = options;
    fprintf(stderr, "[exact-table] %s: read length %d\n", path, length);
    state().store(1);
    return t;
}

inline const Table &get(const bntseq_t *bns, const uint8_t *pac)
{
    static const Table table = load(bns, pac);
    return table;
}

// XS for a full-length exact match of a table-length read starting at rb
// (bidirectional coordinate), or -1.
inline int lookup(const Table &t, int64_t rb)
{
    if (!t.bytes) return -1;
    int64_t entry;
    if (rb < t.l_pac) {
        if (rb + t.length > t.l_pac) return -1;
        entry = 2 * rb;
    } else {
        const int64_t pos = 2 * t.l_pac - (rb + t.length);
        if (pos < 0) return -1;
        entry = 2 * pos + 1;
    }
    const uint8_t v = t.bytes[entry];
    return v == 255 ? -1 : v;
}

// The synthetic region of a fast read: its own full-length exact match at rb
// with score l_query, the table's runner-up score as csub (stock's printed XS
// and single-end MAPQ use max(sub, csub)), seed coverage l_query.
inline mem_alnreg_t make_region(const mem_opt_t *opt, const bntseq_t *bns, int64_t rb, int l_query, int xs)
{
    mem_alnreg_t r;
    memset(&r, 0, sizeof(r));
    int is_rev;
    r.rid = bns_pos2rid(bns, bns_depos(bns, rb, &is_rev));
    r.rb = rb; r.re = rb + l_query; r.qb = 0; r.qe = l_query;
    r.score = r.truesc = l_query * opt->a;
    r.sub = 0; r.csub = xs; r.alt_sc = 0; r.sub_n = 0;
    r.w = opt->w; r.seedcov = l_query; r.seedlen0 = l_query;
    r.secondary = -1; r.secondary_all = -1; r.frac_rep = 0.f;
    r.c = nullptr;
    return r;
}

// Default scoring and output: the conditions under which the table was built
// and under which the SAM-stage argument holds.
inline bool usable(const mem_opt_t *opt, const Table &t)
{
    // The builder's options, plus the paired-end values the SAM-stage argument
    // uses (unpaired penalty 17), at default scoring.
    static const bool same = !t.bytes || options_fingerprint(opt) == t.options;
    const bool ok = t.bytes && same && opt->a == 1 && opt->b == 4 && opt->o_del == 6 && opt->e_del == 1 &&
                    opt->o_ins == 6 && opt->e_ins == 1 && opt->pen_clip5 == 5 && opt->pen_clip3 == 5 &&
                    opt->pen_unpaired == 17 && opt->flag == MEM_F_PE;
    // The options are fixed for the run, so an unusable table stays unused.
    if (!ok && t.bytes && state().exchange(2) != 2)
        fprintf(stderr, "[exact-table] not used: the run's options differ from the table's\n");
    return ok;
}

// Optional minimizer index (BWAOPT_EXACT_TABLE_INDEX), bound to the same
// reference. It finds a read's candidate position before any seeding.
struct MinIndex {
    const exact_minindex::Slot *slots = nullptr;
    uint32_t bits = 0;
    int64_t l_pac = 0;
};

inline MinIndex load_index(const bntseq_t *bns, const uint8_t *pac)
{
    namespace mi = exact_minindex;
    MinIndex x;
    const char *path = getenv("BWAOPT_EXACT_TABLE_INDEX");
    if (!path || !*path) return x;
    const int fd = open(path, O_RDONLY);
    struct stat st;
    mi::Header h;
    if (fd < 0 || fstat(fd, &st) != 0 || pread(fd, &h, sizeof h, 0) != (ssize_t)sizeof h ||
        memcmp(h.magic, "XTMINI1", 8) != 0 || h.k != (uint32_t)mi::K || h.w != (uint32_t)mi::W ||
        h.bits < 10 || h.bits > 40 ||
        (uint64_t)st.st_size != sizeof h + (uint64_t(1) << h.bits) * sizeof(mi::Slot) ||
        h.l_pac != (uint64_t)bns->l_pac) {
        fprintf(stderr, "[exact-table] %s is not a minimizer index for this reference\n", path);
        exit(EXIT_FAILURE);
    }
    if (std::string(h.pac_hash) != pac_hash(pac, bns->l_pac)) {
        fprintf(stderr, "[exact-table] %s was built from different reference bases\n", path);
        exit(EXIT_FAILURE);
    }
    void *map = mmap(nullptr, st.st_size, PROT_READ, MAP_SHARED, fd, 0);
    close(fd);
    if (map == MAP_FAILED) { fprintf(stderr, "[exact-table] cannot map %s\n", path); exit(EXIT_FAILURE); }
    x.slots = reinterpret_cast<const mi::Slot *>(static_cast<const char *>(map) + sizeof h);
    x.bits = h.bits;
    x.l_pac = bns->l_pac;
    fprintf(stderr, "[exact-table] minimizer index %s: %llu minimizers\n", path, (unsigned long long)h.entries);
    return x;
}

inline const MinIndex &get_index(const bntseq_t *bns, const uint8_t *pac)
{
    static const MinIndex index = load_index(bns, pac);
    return index;
}

// Minimum-hash canonical 32-mers of a read: hash, and up to 4 offsets attaining it.
struct IndexBest {
    uint64_t hash;
    int n, o[4];
    uint64_t key[4];
    bool fwd[4];
};

// Scalar: false for a read with a base other than A/C/G/T.
inline bool index_min_scalar(const uint8_t *q, int len, IndexBest &b)
{
    namespace mi = exact_minindex;
    uint64_t fwd = 0, rev = 0;
    b.hash = ~uint64_t(0); b.n = 0;
    for (int i = 0; i < len; ++i) {
        const uint64_t c = q[i];
        if (c > 3) return false;
        fwd = (fwd << 2) | c;
        rev = (rev >> 2) | ((3 - c) << 62);
        if (i < mi::K - 1) continue;
        const uint64_t key = fwd < rev ? fwd : rev;
        const uint64_t h = mi::mix(key);
        const int o = i - mi::K + 1;
        if (h < b.hash) { b.hash = h; b.n = 0; }
        if (h == b.hash && b.n < 4) { b.o[b.n] = o; b.key[b.n] = key; b.fwd[b.n] = fwd <= rev; ++b.n; }
    }
    return true;
}

// The same for a read of exactly W + K - 1 = 150 bases with AVX-512 (8 k-mers per vector).
// Gives the same result as index_min_scalar (checked by tmp microbenchmark on every S read).
__attribute__((target("avx512f,avx512bw,avx512dq,avx512vl")))
inline bool index_min_vec150(const uint8_t *q, IndexBest &b)
{
    namespace mi = exact_minindex;
    constexpr int L = mi::W + mi::K - 1, NK = mi::W;
    alignas(64) uint64_t pk[8] = {0};
    const __m512i three = _mm512_set1_epi8(3);
    for (int c = 0; c < 3; ++c) {
        const int n = c < 2 ? 64 : L - 128;
        const __mmask64 m = n == 64 ? ~0ull : ((1ull << n) - 1);
        const __m512i v = _mm512_maskz_loadu_epi8(m, q + 64 * c);
        if (_mm512_mask_cmpgt_epu8_mask(m, v, three)) return false;
        __m512i s = _mm512_maddubs_epi16(v, _mm512_set1_epi16(0x0104));
        s = _mm512_madd_epi16(s, _mm512_set1_epi32(0x00010010));
        const __m128i bytes = _mm512_cvtepi32_epi8(s);
        uint64_t lo, hi;
        memcpy(&lo, &bytes, 8); memcpy(&hi, (const char *)&bytes + 8, 8);
        pk[2 * c] = __builtin_bswap64(lo); pk[2 * c + 1] = __builtin_bswap64(hi);
    }
    const __m512i pkv = _mm512_load_si512(pk);
    const __m512i idx0 = _mm512_setr_epi64(0, 1, 2, 3, 4, 5, 6, 7);
    const __m512i m33 = _mm512_set1_epi64(0x3333333333333333LL), m0f = _mm512_set1_epi64(0x0f0f0f0f0f0f0f0fLL);
    // _mm512_set_epi8 needs GCC 9; the same constant, element 0 first.
    alignas(64) static const uint8_t bsw_bytes[64] = {
        7, 6, 5, 4, 3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8,
        23, 22, 21, 20, 19, 18, 17, 16, 31, 30, 29, 28, 27, 26, 25, 24,
        39, 38, 37, 36, 35, 34, 33, 32, 47, 46, 45, 44, 43, 42, 41, 40,
        55, 54, 53, 52, 51, 50, 49, 48, 63, 62, 61, 60, 59, 58, 57, 56};
    const __m512i bsw = _mm512_load_si512(bsw_bytes);
    alignas(64) uint64_t H[128], KEY[128];
    uint8_t FW[128];
    __m512i vmin = _mm512_set1_epi64(-1);
    for (int o0 = 0; o0 < NK; o0 += 8) {
        const __m512i o = _mm512_add_epi64(idx0, _mm512_set1_epi64(o0));
        const __m512i w = _mm512_srli_epi64(o, 5);
        const __m512i r2 = _mm512_slli_epi64(_mm512_and_si512(o, _mm512_set1_epi64(31)), 1);
        const __m512i a = _mm512_permutexvar_epi64(w, pkv);
        const __m512i c = _mm512_permutexvar_epi64(_mm512_add_epi64(w, _mm512_set1_epi64(1)), pkv);
        // srlv by 64 gives 0, as needed when the k-mer starts at a word boundary
        const __m512i f = _mm512_or_si512(_mm512_sllv_epi64(a, r2),
                                          _mm512_srlv_epi64(c, _mm512_sub_epi64(_mm512_set1_epi64(64), r2)));
        __m512i x = _mm512_xor_si512(f, _mm512_set1_epi64(-1));
        x = _mm512_or_si512(_mm512_and_si512(_mm512_srli_epi64(x, 2), m33), _mm512_slli_epi64(_mm512_and_si512(x, m33), 2));
        x = _mm512_or_si512(_mm512_and_si512(_mm512_srli_epi64(x, 4), m0f), _mm512_slli_epi64(_mm512_and_si512(x, m0f), 4));
        const __m512i rv = _mm512_shuffle_epi8(x, bsw);
        const __mmask8 fwdle = _mm512_cmple_epu64_mask(f, rv);
        const __m512i key = _mm512_min_epu64(f, rv);
        __m512i h = key;
        h = _mm512_xor_si512(h, _mm512_srli_epi64(h, 31)); h = _mm512_mullo_epi64(h, _mm512_set1_epi64(0x7fb5d329728ea185LL));
        h = _mm512_xor_si512(h, _mm512_srli_epi64(h, 27)); h = _mm512_mullo_epi64(h, _mm512_set1_epi64((long long)0x81dadef4bc2dd44dULL));
        h = _mm512_xor_si512(h, _mm512_srli_epi64(h, 33));
        const __mmask8 valid = o0 + 8 <= NK ? 0xff : (__mmask8)((1u << (NK - o0)) - 1);
        h = _mm512_mask_mov_epi64(_mm512_set1_epi64(-1), valid, h);
        vmin = _mm512_min_epu64(vmin, h);
        _mm512_store_si512(H + o0, h);
        _mm512_store_si512(KEY + o0, key);
        for (int j = 0; j < 8; ++j) FW[o0 + j] = (fwdle >> j) & 1;
    }
    b.hash = _mm512_reduce_min_epu64(vmin); b.n = 0;
    const __m512i bm = _mm512_set1_epi64(b.hash);
    for (int o0 = 0; o0 < NK && b.n < 4; o0 += 8) {
        unsigned m = _mm512_cmpeq_epu64_mask(_mm512_load_si512(H + o0), bm);
        while (m && b.n < 4) {
            const int j = o0 + __builtin_ctz(m);
            m &= m - 1;
            if (j >= NK) break;
            b.o[b.n] = j; b.key[b.n] = KEY[j]; b.fwd[b.n] = FW[j]; ++b.n;
        }
    }
    return true;
}

inline bool index_vector_ok()
{
    static const bool ok = __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") &&
                           __builtin_cpu_supports("avx512dq") && __builtin_cpu_supports("avx512vl");
    return ok;
}

// Candidate start and strand for minimizer c of b from the index, or -1.
inline int64_t index_candidate(const MinIndex &x, const IndexBest &b, int c, int len, bool &forward)
{
    namespace mi = exact_minindex;
    const uint64_t mask = (uint64_t(1) << x.bits) - 1;
    for (uint64_t h = mi::slot_of(b.key[c], x.bits);; h = (h + 1) & mask) {
        const mi::Slot &s = x.slots[h];
        if (s.pos == mi::EMPTY) return -1;
        if (s.key != b.key[c]) continue;
        if (s.pos == mi::MULTI) return -1;
        forward = b.fwd[c] == (s.forward != 0);
        const int64_t start = forward ? (int64_t)s.pos - b.o[c] : (int64_t)s.pos - (len - mi::K - b.o[c]);
        return start < 0 || start + len > x.l_pac ? -1 : start;
    }
}

// Whether the read equals the reference at start (forward) or its reverse complement there.
inline bool index_confirm(const uint8_t *pac, const uint8_t *q, int len, int64_t start, bool forward)
{
    namespace mi = exact_minindex;
    for (int i = 0; i < len; ++i)
        if (q[i] != (forward ? mi::pac_base(pac, start + i) : 3 - mi::pac_base(pac, start + len - 1 - i))) return false;
    return true;
}

// The bidirectional start (rb) of the reference copy of each read q[k] (len[k] codes), found through the
// minimizer index and confirmed base by base against the reference, or -1. Only a confirmed copy is returned.
// Reads are handled in groups of 16: minimizers and slot prefetches, then slots and reference prefetches,
// then the base comparison.
inline void index_locate_batch(const MinIndex &x, const uint8_t *pac, const uint8_t *const *q, const int *len,
                               int m, int64_t *out)
{
    namespace mi = exact_minindex;
    constexpr int G = 16;
    const bool vec = index_vector_ok();
    IndexBest b[G];
    bool ok[G], fw[G];
    int64_t start[G];
    for (int g0 = 0; g0 < m; g0 += G) {
        const int n = m - g0 < G ? m - g0 : G;
        for (int k = 0; k < n; ++k) {
            const int i = g0 + k;
            ok[k] = x.slots && len[i] >= mi::W + mi::K - 1 &&
                    (vec && len[i] == mi::W + mi::K - 1 ? index_min_vec150(q[i], b[k]) : index_min_scalar(q[i], len[i], b[k]));
            if (ok[k]) __builtin_prefetch(&x.slots[mi::slot_of(b[k].key[0], x.bits)]);
        }
        for (int k = 0; k < n; ++k) {
            start[k] = ok[k] ? index_candidate(x, b[k], 0, len[g0 + k], fw[k]) : -1;
            if (start[k] >= 0) {
                __builtin_prefetch(pac + (start[k] >> 2));
                __builtin_prefetch(pac + ((start[k] + len[g0 + k] - 1) >> 2));
            }
        }
        for (int k = 0; k < n; ++k) {
            const int i = g0 + k;
            out[i] = -1;
            if (!ok[k]) continue;
            for (int c = 0; c < b[k].n; ++c) {
                bool f = fw[k];
                const int64_t s = c == 0 ? start[k] : index_candidate(x, b[k], c, len[i], f);
                if (s >= 0 && index_confirm(pac, q[i], len[i], s, f)) {
                    out[i] = f ? s : 2 * x.l_pac - (s + len[i]);
                    break;
                }
            }
        }
    }
}

// Per-thread state of the fast path.
struct Local {
    bool disabled = false;     // align every read (rerun or SAM-stage fallback)
    bool uncertified = false;  // a regrouped lane failed the certificate
    bool force_stock = false;  // the table-free rerun of such a block: stock extension schedule
    std::vector<char> fast;    // reads given a synthetic region in the last alignment call
    std::vector<int64_t> seed_rb;  // seeding: rb of a fast read's exact match, or -1
    std::vector<int64_t> pre_rb;   // found through the minimizer index before seeding (masked reads)
    int pre_len = 0;               // their length, kept for SMEM dispatch like memo hits
};

inline Local &local()
{
    static thread_local Local l;
    return l;
}

// Fast reads awaiting the SAM stage's decision, keyed by the read's region
// vector in the batch.
// Reads that took the table route, keyed by their region vector, from seeding
// until the SAM stage. Sharded by address so that pool workers rarely share a
// lock: one global lock serialized every fast read at high thread counts.
class Store {
public:
    bool insert(const mem_alnreg_v *read)
    {
        Shard &s = shard(read);
        std::lock_guard<std::mutex> guard(s.lock);
        return s.reads.insert(read).second;
    }
    bool erase(const mem_alnreg_v *read)
    {
        Shard &s = shard(read);
        std::lock_guard<std::mutex> guard(s.lock);
        return s.reads.erase(read) != 0;
    }

private:
    static constexpr size_t shards = 1024;
    struct alignas(64) Shard {
        std::mutex lock;
        std::unordered_set<const mem_alnreg_v *> reads;
    };
    Shard &shard(const mem_alnreg_v *read)
    {
        return shard_[(reinterpret_cast<uintptr_t>(read) / sizeof(mem_alnreg_v)) % shards];
    }
    Shard shard_[shards];
};

inline Store &store()
{
    static Store s;
    return s;
}

// The builder's certificate log (BWAOPT_EXACT_TABLE_CERT_LOG). "#complete" is
// written only when the aligner finishes without error, so a log that lacks
// it never certifies a table.
inline FILE *&cert_log_file()
{
    static FILE *file = nullptr;
    return file;
}

inline void finish_cert_log()
{
    FILE *&file = cert_log_file();
    if (!file) return;
    fprintf(file, "#complete\n");
    fclose(file);
    file = nullptr;
}

struct Counters {
    std::atomic<long> fast{0}, kept{0}, fallback{0}, rerun{0}, indexed{0};
    std::atomic<bool> reported{false};
    // Printed once: at the end of main_mem (nubwa run aligns in a child that
    // ends with _Exit, which skips static destructors), else at exit.
    void report()
    {
        if (reported.exchange(true)) return;
        if (fast.load() || rerun.load())
            fprintf(stderr, "[exact-table] fast reads %ld, pairs kept %ld, pairs realigned %ld, blocks rerun %ld, "
                    "found through the index %ld\n",
                    fast.load(), kept.load(), fallback.load(), rerun.load(), indexed.load());
    }
    ~Counters() { report(); }
};

inline Counters &counters()
{
    static Counters c;
    return c;
}

}  // namespace exact_table
