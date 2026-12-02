// Differential test of the vendored DEFLATE decoder against zlib.
//
// Every case is a DEFLATE stream. It is decoded by zlib (raw inflate) and by the
// decoder under test, and the two must agree on acceptance, on the bytes
// produced and on the bytes consumed. Streams that zlib accepts are wrapped in
// BGZF and gzip framing with correct and corrupted trailers, and the member
// decoder used by the FASTQ reader is compared with zlib's gzip inflate.
//
// Streams come from a grammar (stored, fixed and dynamic blocks with
// out-of-range and degenerate code lengths), from mutations of zlib and
// libdeflate output and of real BGZF members, and from truncations.
//
// Build with -DINFLATE_DIFF_STOCK to test unmodified libdeflate instead of the
// vendored decoder. The differences it reports are the ones the vendored copy
// removes.

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <string>
#include <thread>
#include <vector>

#include <zlib.h>

#include "deflate_stream.h"
#include "gzip_member.h"
#include "nubwa_inflate.h"

namespace {

using Bytes = std::vector<uint8_t>;

constexpr size_t kCap = 2u << 20; // largest output compared

struct Rng {
    uint64_t s[4];
    explicit Rng(uint64_t seed)
    {
        for (auto &x : s) {
            seed += 0x9e3779b97f4a7c15ull;
            uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
            x = z ^ (z >> 31);
        }
    }
    static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    uint64_t next()
    {
        const uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        return r;
    }
    uint64_t below(uint64_t n) { return n ? next() % n : 0; }
    int range(int lo, int hi) { return lo + int(below(uint64_t(hi - lo + 1))); }
    bool chance(int percent) { return int(below(100)) < percent; }
    bool permille(int p) { return int(below(1000)) < p; }
};

struct Bits {
    Bytes v;
    uint64_t acc = 0;
    int n = 0;
    void put(uint32_t value, int bits)
    {
        acc |= uint64_t(value) << n;
        n += bits;
        while (n >= 8) {
            v.push_back(uint8_t(acc));
            acc >>= 8;
            n -= 8;
        }
    }
    void huff(uint32_t code, int len)
    {
        uint32_t r = 0;
        for (int i = 0; i < len; i++) r |= ((code >> i) & 1u) << (len - 1 - i);
        put(r, len);
    }
    void align()
    {
        if (n) {
            v.push_back(uint8_t(acc));
            acc = 0;
            n = 0;
        }
    }
    Bytes finish()
    {
        align();
        return std::move(v);
    }
};

struct Code {
    std::vector<uint8_t> len;
    std::vector<uint32_t> code;
    void assign()
    {
        int count[16] = {0};
        for (uint8_t l : len)
            if (l) count[l]++;
        uint32_t next[17] = {0}, c = 0;
        for (int b = 1; b <= 15; b++) {
            c = (c + count[b - 1]) << 1;
            next[b] = c;
        }
        code.assign(len.size(), 0);
        for (size_t i = 0; i < len.size(); i++)
            if (len[i]) code[i] = (next[len[i]]++) & ((1u << len[i]) - 1);
    }
};

const uint16_t LBASE[29] = {3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
const uint8_t LEXT[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
const uint16_t DBASE[30] = {1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577};
const uint8_t DEXT[30] = {0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};
const uint8_t PERM[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};

// ---- code length generators -------------------------------------------------

// Depths of a complete prefix code with k >= 2 leaves, none deeper than maxlen.
std::vector<int> complete_depths(Rng &rng, int k, int maxlen)
{
    std::vector<int> d = {1, 1};
    const int strategy = rng.range(0, 2);
    while (int(d.size()) < k) {
        int idx = -1;
        if (strategy == 0) {
            for (int tries = 0; tries < 64 && idx < 0; tries++) {
                int c = int(rng.below(d.size()));
                if (d[c] < maxlen) idx = c;
            }
        }
        if (idx < 0) {
            for (size_t i = 0; i < d.size(); i++) {
                if (d[i] >= maxlen) continue;
                if (idx < 0 || (strategy == 1 ? d[i] > d[idx] : d[i] < d[idx])) idx = int(i);
            }
        }
        if (idx < 0) break;
        d[idx]++;
        d.push_back(d[idx]);
    }
    return d;
}

std::vector<int> choose_symbols(Rng &rng, int n, int k, int must = -1)
{
    std::vector<int> all(n);
    std::iota(all.begin(), all.end(), 0);
    for (int i = 0; i < k && i < n; i++) std::swap(all[i], all[i + int(rng.below(n - i))]);
    all.resize(std::min(k, n));
    if (must >= 0 && must < n && std::find(all.begin(), all.end(), must) == all.end() && !all.empty())
        all[rng.below(all.size())] = must;
    return all;
}

std::vector<uint8_t> complete_lens(Rng &rng, int n, int k, int maxlen, int must = -1)
{
    k = std::max(2, std::min(k, std::min(n, 1 << maxlen)));
    std::vector<uint8_t> lens(n, 0);
    if (n < 2) return lens;
    const auto syms = choose_symbols(rng, n, k, must);
    const auto depths = complete_depths(rng, int(syms.size()), maxlen);
    for (size_t i = 0; i < syms.size() && i < depths.size(); i++) lens[syms[i]] = uint8_t(depths[i]);
    return lens;
}

void single(std::vector<uint8_t> &lens, Rng &rng, int sym, int len)
{
    std::fill(lens.begin(), lens.end(), 0);
    if (sym < 0) sym = int(rng.below(lens.size()));
    lens[sym] = uint8_t(len);
}

void drop_some(std::vector<uint8_t> &lens, Rng &rng, int keep)
{
    for (int t = int(rng.range(1, 2)); t > 0; t--) {
        for (int tries = 0; tries < 50; tries++) {
            int i = int(rng.below(lens.size()));
            if (lens[i] && i != keep) {
                lens[i] = 0;
                break;
            }
        }
    }
}

void oversubscribe(std::vector<uint8_t> &lens, Rng &rng)
{
    for (int tries = 0; tries < 50; tries++) {
        int i = int(rng.below(lens.size()));
        if (lens[i] > 1) {
            lens[i]--;
            return;
        }
    }
    int a = int(rng.below(lens.size()));
    lens[a] = 1;
    lens[(a + 1) % lens.size()] = 1;
    lens[(a + 2) % lens.size()] = 1;
}

void sparse(std::vector<uint8_t> &lens, Rng &rng, int maxlen)
{
    const int density = rng.range(2, 60);
    for (auto &l : lens) l = rng.chance(density) ? uint8_t(rng.range(1, maxlen)) : 0;
}

thread_local uint32_t t_lit_modes, t_dist_modes, t_pre_modes;
thread_local bool t_exact; // directed cases: no random perturbation of the headers

std::vector<uint8_t> litlen_lens(Rng &rng, int n)
{
    std::vector<uint8_t> lens(n, 0);
    const int m = rng.range(0, 99);
    {
        static const int edges[] = {45, 55, 62, 68, 73, 76, 79, 82, 86, 92, 100};
        int mode = 0;
        while (m >= edges[mode]) mode++;
        t_lit_modes |= 1u << mode;
    }
    const int k_any = 2 + int(rng.below(rng.chance(70) ? 60 : unsigned(n - 1)));
    if (m < 45) {
        lens = complete_lens(rng, n, k_any, 15, rng.chance(97) ? 256 : -1);
    } else if (m < 55) {
        lens = complete_lens(rng, n, rng.range(2, 8), 15, 256);
    } else if (m < 62) {
        lens = complete_lens(rng, n, k_any, 15, 256);
        drop_some(lens, rng, 256);
    } else if (m < 68) {
        lens = complete_lens(rng, n, k_any, 15, 256);
        oversubscribe(lens, rng);
    } else if (m < 73) {
        single(lens, rng, 256, 1);
    } else if (m < 76) {
        single(lens, rng, 256, rng.range(2, 15));
    } else if (m < 79) {
        // empty code
    } else if (m < 82) {
        lens = complete_lens(rng, n, k_any, 15);
        lens[256] = 0;
    } else if (m < 86) {
        single(lens, rng, rng.range(0, 255), 1);
    } else if (m < 92) {
        sparse(lens, rng, 15);
        if (rng.chance(80)) lens[256] = uint8_t(rng.range(1, 15));
    } else {
        lens[256] = 1;
        lens[rng.range(0, 255)] = 1;
    }
    return lens;
}

std::vector<uint8_t> dist_lens(Rng &rng, int n)
{
    std::vector<uint8_t> lens(n, 0);
    const int m = rng.range(0, 99);
    {
        static const int edges[] = {45, 60, 70, 75, 82, 88, 95, 100};
        int mode = 0;
        while (m >= edges[mode]) mode++;
        t_dist_modes |= 1u << mode;
    }
    if (n < 2 && m < 45) {
        single(lens, rng, 0, 1);
    } else if (m < 45) {
        lens = complete_lens(rng, n, 2 + int(rng.below(unsigned(n - 1))), 15);
    } else if (m < 60) {
        single(lens, rng, -1, 1);
    } else if (m < 70) {
        // empty code
    } else if (m < 75) {
        single(lens, rng, -1, rng.range(2, 15));
    } else if (m < 82 && n >= 2) {
        lens = complete_lens(rng, n, 2 + int(rng.below(unsigned(n - 1))), 15);
        drop_some(lens, rng, -1);
    } else if (m < 88 && n >= 2) {
        lens = complete_lens(rng, n, 2 + int(rng.below(unsigned(n - 1))), 15);
        oversubscribe(lens, rng);
    } else if (m < 95) {
        sparse(lens, rng, 15);
    } else if (n >= 2) {
        lens = complete_lens(rng, n, rng.range(2, 4), 15);
    }
    return lens;
}

// ---- token streams ----------------------------------------------------------

struct Tokens {
    const Code &lit, &dist;
    int outlen;
};

int pick_symbol(Rng &rng, const Code &c, int lo, int hi)
{
    hi = std::min<int>(hi, int(c.len.size()) - 1);
    if (hi < lo) return -1;
    for (int tries = 0; tries < 24; tries++) {
        int s = rng.range(lo, hi);
        if (c.len[s]) return s;
    }
    for (int s = lo; s <= hi; s++)
        if (c.len[s]) return s;
    return -1;
}

void emit_symbol(Bits &b, const Code &c, int s, Rng &rng)
{
    if (s >= 0 && s < int(c.len.size()) && c.len[s]) b.huff(c.code[s], c.len[s]);
    else b.put(uint32_t(rng.next()), rng.range(1, 9)); // not encodable: noise
}

void emit_tokens(Bits &b, const Code &lit, const Code &dist, Rng &rng, int &outlen, bool final_eob)
{
    int ntok = rng.chance(60) ? rng.range(0, 40) : rng.chance(90) ? rng.range(0, 600) : rng.range(0, 20000);
    const int noise = rng.chance(10) ? rng.range(1, 4) : 0;
    for (int t = 0; t < ntok; t++) {
        if (noise && rng.permille(noise * 10)) b.put(uint32_t(rng.next()), rng.range(1, 5));
        const int r = rng.range(0, 99);
        if (r < 55 || (outlen == 0 && r < 90)) {
            int s = pick_symbol(rng, lit, 0, 255);
            emit_symbol(b, lit, s, rng);
            outlen++;
        } else if (r < 92) {
            int ls = pick_symbol(rng, lit, 257, 287);
            emit_symbol(b, lit, ls, rng);
            int len = 3, ext = 0;
            if (ls >= 257) {
                const int idx = ls - 257;
                if (idx < 29) {
                    len = LBASE[idx];
                    ext = LEXT[idx];
                } else {
                    len = 258;
                }
            }
            const uint32_t ev = ext ? uint32_t(rng.below(1u << ext)) : 0;
            if (ext) b.put(ev, ext);
            len += int(ev);
            int dsym = -1, dev = 0, dext = 0;
            if (rng.chance(88) && outlen > 0) {
                int maxd = std::min(outlen, 32768);
                int d = rng.chance(50) ? rng.range(1, std::min(maxd, 8)) : 1 + int(rng.below(unsigned(maxd)));
                int s = 29;
                while (s > 0 && DBASE[s] > d) s--;
                if (s < int(dist.len.size()) && dist.len[s]) {
                    dsym = s;
                    dext = DEXT[s];
                    dev = d - DBASE[s];
                }
            }
            if (dsym < 0) {
                dsym = pick_symbol(rng, dist, 0, 31);
                if (dsym >= 0) {
                    dext = dsym < 30 ? DEXT[dsym] : 13;
                    dev = int(rng.below(1u << dext));
                }
            }
            emit_symbol(b, dist, dsym, rng);
            if (dext) b.put(uint32_t(dev), dext);
            outlen += len;
        } else if (r < 97) {
            int s = pick_symbol(rng, lit, 0, 287);
            emit_symbol(b, lit, s, rng);
            if (s == 256) return;
            outlen++;
        } else {
            b.put(uint32_t(rng.next()), rng.range(1, 12));
        }
    }
    if (final_eob || rng.chance(97)) emit_symbol(b, lit, 256, rng);
}

const Code &fixed_lit()
{
    static const Code c = [] {
        Code c;
        c.len.assign(288, 0);
        for (int i = 0; i < 144; i++) c.len[i] = 8;
        for (int i = 144; i < 256; i++) c.len[i] = 9;
        for (int i = 256; i < 280; i++) c.len[i] = 7;
        for (int i = 280; i < 288; i++) c.len[i] = 8;
        c.assign();
        return c;
    }();
    return c;
}

const Code &fixed_dist()
{
    static const Code c = [] {
        Code c;
        c.len.assign(32, 5);
        c.assign();
        return c;
    }();
    return c;
}

struct PreSym {
    int sym, ebits, eval;
};

std::vector<PreSym> rle(Rng &rng, const std::vector<uint8_t> &lens)
{
    std::vector<PreSym> out;
    const size_t n = lens.size();
    for (size_t i = 0; i < n;) {
        const uint8_t v = lens[i];
        size_t run = 1;
        while (i + run < n && lens[i + run] == v) run++;
        if (v == 0 && run >= 3 && (t_exact || rng.chance(85))) {
            size_t r = std::min<size_t>(run, size_t(rng.range(3, 138)));
            if (r <= 10 && rng.chance(60)) out.push_back({17, 3, int(r - 3)});
            else if (r >= 11) out.push_back({18, 7, int(r - 11)});
            else {
                out.push_back({17, 3, int(r - 3)});
            }
            i += r;
        } else if (v != 0 && i > 0 && lens[i - 1] == v && run >= 3 && !t_exact && rng.chance(70)) {
            size_t r = std::min<size_t>(run, size_t(rng.range(3, 6)));
            out.push_back({16, 2, int(r - 3)});
            i += r;
        } else {
            out.push_back({v, 0, 0});
            i++;
        }
    }
    if (t_exact) return out;
    if (rng.chance(3)) out.insert(out.begin(), {16, 2, rng.range(0, 3)});
    if (rng.chance(3)) out.push_back({rng.chance(50) ? 18 : 17, rng.chance(50) ? 7 : 3, rng.range(0, 7)});
    if (rng.chance(2) && !out.empty()) out[rng.below(out.size())] = {rng.range(0, 18), 0, 0};
    return out;
}

// Writes a dynamic block header for the given code lengths.
void dynamic_header(Bits &b, Rng &rng, bool final, int nlen, int ndist, const std::vector<uint8_t> &ll,
                    const std::vector<uint8_t> &dl)
{
    std::vector<uint8_t> all = ll;
    all.insert(all.end(), dl.begin(), dl.end());
    auto syms = rle(rng, all);

    // Precode.
    bool used[19] = {false};
    for (auto &s : syms) used[s.sym] = true;
    std::vector<int> uses;
    for (int i = 0; i < 19; i++)
        if (used[i]) uses.push_back(i);
    Code pre;
    pre.len.assign(19, 0);
    if (!t_exact && rng.chance(20)) {
        int extra = rng.range(1, 5);
        for (int e = 0; e < extra; e++) uses.push_back(rng.range(0, 18));
        std::sort(uses.begin(), uses.end());
        uses.erase(std::unique(uses.begin(), uses.end()), uses.end());
    }
    if (uses.size() == 1 && !t_exact && rng.chance(88)) uses.push_back((uses[0] + 1) % 19);
    if (uses.size() >= 2) {
        auto d = complete_depths(rng, int(uses.size()), 7);
        for (size_t i = 0; i < uses.size() && i < d.size(); i++) pre.len[uses[i]] = uint8_t(d[i]);
    } else if (uses.size() == 1) {
        pre.len[uses[0]] = uint8_t(t_exact || rng.chance(80) ? 1 : rng.range(2, 7));
    }
    if (!t_exact && rng.chance(6)) {
        const int m = rng.range(0, 3);
        t_pre_modes |= 1u << m;
        if (m == 0) drop_some(pre.len, rng, -1);
        else if (m == 1) oversubscribe(pre.len, rng);
        else if (m == 2) sparse(pre.len, rng, 7);
        else std::fill(pre.len.begin(), pre.len.end(), 0);
    }
    pre.assign();
    int last = 3;
    for (int i = 0; i < 19; i++)
        if (pre.len[PERM[i]]) last = std::max(last, i);
    int hclen = last + 1;
    if (!t_exact && rng.chance(15)) hclen = rng.range(4, 19);
    if (!t_exact && rng.chance(3)) hclen = rng.range(4, 19);

    int hlit = nlen - 257, hdist = ndist - 1;
    if (!t_exact && rng.chance(3)) hlit = rng.range(0, 31);
    if (!t_exact && rng.chance(3)) hdist = rng.range(0, 31);
    b.put(final ? 1 : 0, 1);
    b.put(2, 2);
    b.put(uint32_t(hlit), 5);
    b.put(uint32_t(hdist), 5);
    b.put(uint32_t(hclen - 4), 4);
    for (int i = 0; i < hclen; i++) b.put(pre.len[PERM[i]], 3);
    for (auto &s : syms) {
        if (pre.len[s.sym]) b.huff(pre.code[s.sym], pre.len[s.sym]);
        if (s.ebits) b.put(uint32_t(s.eval), s.ebits);
    }
}

void emit_dynamic(Bits &b, Rng &rng, bool final, int &outlen)
{
    int nlen = rng.chance(92) ? rng.range(257, 286) : rng.range(287, 288);
    int ndist = rng.chance(92) ? rng.range(1, 30) : rng.range(31, 32);
    if (rng.chance(30)) nlen = rng.chance(50) ? 257 + int(rng.below(30)) : 286;
    auto ll = litlen_lens(rng, nlen);
    auto dl = dist_lens(rng, ndist);
    dynamic_header(b, rng, final, nlen, ndist, ll, dl);
    Code lit, dist;
    lit.len = ll;
    dist.len = dl;
    lit.assign();
    dist.assign();
    emit_tokens(b, lit, dist, rng, outlen, false);
}

Bytes grammar_stream(Rng &rng)
{
    Bits b;
    int outlen = 0;
    const int nblocks = rng.chance(70) ? 1 : rng.range(2, 5);
    for (int i = 0; i < nblocks; i++) {
        bool final = i == nblocks - 1;
        if (rng.chance(4)) final = !final;
        const int type = rng.range(0, 99);
        if (type < 14) {
            b.put(final, 1);
            b.put(0, 2);
            b.align();
            int len = rng.chance(60) ? rng.range(0, 40) : rng.range(0, 3000);
            if (rng.chance(1)) len = 65535;
            uint32_t nlen = (~uint32_t(len)) & 0xffff;
            if (rng.chance(5)) nlen = uint32_t(rng.below(65536));
            b.put(uint32_t(len), 16);
            b.put(nlen, 16);
            int have = rng.chance(95) ? len : rng.range(0, len);
            for (int k = 0; k < have; k++) b.v.push_back(uint8_t(rng.next()));
            outlen += len;
        } else if (type < 40) {
            b.put(final, 1);
            b.put(1, 2);
            emit_tokens(b, fixed_lit(), fixed_dist(), rng, outlen, false);
        } else if (type < 97) {
            emit_dynamic(b, rng, final, outlen);
        } else {
            b.put(final, 1);
            b.put(3, 2); // reserved block type
            b.put(uint32_t(rng.next()), 16);
        }
    }
    Bytes v = b.finish();
    if (rng.chance(8)) {
        int extra = rng.range(1, 9);
        for (int i = 0; i < extra; i++) v.push_back(uint8_t(rng.next()));
    }
    return v;
}

// ---- seed corpus and mutations ------------------------------------------------

Bytes synthetic_payload(Rng &rng)
{
    Bytes p;
    const size_t size = rng.chance(50) ? rng.below(2000) : rng.chance(90) ? rng.below(60000) : rng.below(600000);
    const int kind = rng.range(0, 5);
    if (kind == 0) {
        for (size_t i = 0; i < size; i++) p.push_back(uint8_t(rng.next()));
    } else if (kind == 1) {
        static const char *words[] = {"the", "quick", "brown", "fox", "reads", "ACGT", "map", "genome", "@SRR", "+\n", " ", "\n"};
        while (p.size() < size) {
            const char *w = words[rng.below(12)];
            p.insert(p.end(), w, w + strlen(w));
        }
    } else if (kind == 2 || kind == 3) {
        int id = 0;
        while (p.size() < size) {
            std::string name = "@SRR" + std::to_string(rng.below(100)) + "." + std::to_string(id++) + "/1\n";
            p.insert(p.end(), name.begin(), name.end());
            int len = rng.range(30, 151);
            for (int i = 0; i < len; i++) p.push_back("ACGTN"[rng.chance(99) ? rng.below(4) : 4]);
            p.push_back('\n');
            p.push_back('+');
            p.push_back('\n');
            for (int i = 0; i < len; i++) p.push_back(uint8_t(33 + (kind == 2 ? rng.below(41) : 30 + rng.below(8))));
            p.push_back('\n');
        }
    } else if (kind == 4) {
        const uint8_t v = uint8_t(rng.next());
        p.assign(size, v);
        for (size_t i = 0; i < size / 50; i++) p[rng.below(size)] = uint8_t(rng.next());
    } else {
        Bytes pat;
        for (int i = rng.range(1, 40); i > 0; i--) pat.push_back(uint8_t(rng.next()));
        while (p.size() < size) p.insert(p.end(), pat.begin(), pat.end());
    }
    return p;
}

Bytes zlib_deflate(Rng &rng, const Bytes &in)
{
    z_stream zs;
    memset(&zs, 0, sizeof zs);
    static const int strategies[] = {Z_DEFAULT_STRATEGY, Z_FILTERED, Z_HUFFMAN_ONLY, Z_RLE, Z_FIXED};
    if (deflateInit2(&zs, rng.range(0, 9), Z_DEFLATED, -15, rng.range(1, 9), strategies[rng.below(5)]) != Z_OK) abort();
    Bytes out(deflateBound(&zs, uLong(in.size())) + 64);
    zs.next_in = const_cast<Bytef *>(in.data());
    zs.avail_in = uInt(in.size());
    zs.next_out = out.data();
    zs.avail_out = uInt(out.size());
    if (deflate(&zs, Z_FINISH) != Z_STREAM_END) abort();
    out.resize(zs.total_out);
    deflateEnd(&zs);
    return out;
}

Bytes libdeflate_deflate(Rng &rng, const Bytes &in)
{
    libdeflate_compressor *c = libdeflate_alloc_compressor(rng.range(0, 12));
    Bytes out(libdeflate_deflate_compress_bound(c, in.size()));
    size_t n = libdeflate_deflate_compress(c, in.data(), in.size(), out.data(), out.size());
    libdeflate_free_compressor(c);
    out.resize(n);
    return out;
}

void mutate(Rng &rng, Bytes &v)
{
    const int count = rng.chance(60) ? 1 : rng.chance(80) ? rng.range(2, 4) : rng.range(5, 40);
    for (int i = 0; i < count; i++) {
        if (v.empty()) {
            v.push_back(uint8_t(rng.next()));
            continue;
        }
        const size_t pos = rng.chance(55) ? rng.below(std::min<size_t>(v.size(), 80)) : rng.below(v.size());
        switch (rng.range(0, 9)) {
        case 0:
        case 1:
        case 2:
            v[pos] ^= uint8_t(1u << rng.below(8));
            break;
        case 3:
            v[pos] = uint8_t(rng.next());
            break;
        case 4:
            v.insert(v.begin() + pos, uint8_t(rng.next()));
            break;
        case 5:
            v.erase(v.begin() + pos);
            break;
        case 6: {
            size_t len = std::min<size_t>(v.size() - pos, size_t(rng.range(1, 16)));
            Bytes chunk(v.begin() + pos, v.begin() + pos + len);
            v.insert(v.begin() + rng.below(v.size()), chunk.begin(), chunk.end());
            break;
        }
        case 7:
            std::swap(v[pos], v[rng.below(v.size())]);
            break;
        case 8:
            v[pos] = rng.chance(50) ? 0 : 0xff;
            break;
        case 9:
            v[pos] = uint8_t(v[pos] + rng.range(-2, 2));
            break;
        }
    }
}

struct Seed {
    Bytes stream; // DEFLATE
    int origin;   // 0 synthetic zlib, 1 synthetic libdeflate, 2 real BGZF member, 3 recompressed real FASTQ
};

// ---- decoders -----------------------------------------------------------------

enum Res { ACCEPT, REJECT, OVERFLOWED };

struct Result {
    Res res = REJECT;
    size_t in = 0, out = 0;
    std::string msg;
};

struct Candidate {
#ifdef INFLATE_DIFF_STOCK
    libdeflate_decompressor *d = libdeflate_alloc_decompressor();
    ~Candidate() { libdeflate_free_decompressor(d); }
    int raw(const void *in, size_t n, void *out, size_t cap, size_t *used, size_t *produced)
    {
        return libdeflate_deflate_decompress_ex(d, in, n, out, cap, used, produced);
    }
#else
    nubwa_inflate_decompressor *d = nubwa_inflate_alloc();
    ~Candidate() { nubwa_inflate_free(d); }
    int raw(const void *in, size_t n, void *out, size_t cap, size_t *used, size_t *produced)
    {
        return nubwa_inflate_deflate_ex(d, in, n, out, cap, used, produced);
    }
#endif
};

struct Zlib {
    z_stream raw, gz;
    Zlib()
    {
        memset(&raw, 0, sizeof raw);
        memset(&gz, 0, sizeof gz);
        if (inflateInit2(&raw, -15) != Z_OK || inflateInit2(&gz, 15 + 16) != Z_OK) abort();
    }
    ~Zlib()
    {
        inflateEnd(&raw);
        inflateEnd(&gz);
    }

    // chunk > 0 feeds the input and takes the output in pieces of random size
    // up to `chunk`, as a streaming reader does.
    Result run(z_stream &zs, const uint8_t *in, size_t n, uint8_t *out, size_t cap, Rng *rng, int chunk)
    {
        inflateReset(&zs);
        size_t ip = 0, op = 0;
        zs.next_in = const_cast<Bytef *>(in);
        zs.next_out = out;
        zs.avail_in = chunk ? 0 : uInt(n);
        zs.avail_out = chunk ? 0 : uInt(cap);
        ip = chunk ? 0 : n;
        op = chunk ? 0 : cap;
        int ret;
        for (;;) {
            if (chunk) {
                if (zs.avail_in == 0 && ip < n) {
                    size_t c = std::min<size_t>(n - ip, 1 + rng->below(uint64_t(chunk)));
                    zs.next_in = const_cast<Bytef *>(in) + ip;
                    zs.avail_in = uInt(c);
                    ip += c;
                }
                if (zs.avail_out == 0 && op < cap) {
                    size_t c = std::min<size_t>(cap - op, 1 + rng->below(uint64_t(chunk)));
                    zs.next_out = out + op;
                    zs.avail_out = uInt(c);
                    op += c;
                }
            }
            ret = inflate(&zs, Z_NO_FLUSH);
            if (ret == Z_STREAM_END || ret == Z_DATA_ERROR) break;
            if (ret == Z_BUF_ERROR && zs.avail_in == 0 && ip >= n) break;
            if (ret == Z_BUF_ERROR && zs.avail_out == 0 && op >= cap) break;
            if (ret != Z_OK && ret != Z_BUF_ERROR) abort();
        }
        Result r;
        r.in = zs.total_in;
        r.out = zs.total_out;
        if (ret == Z_STREAM_END) r.res = ACCEPT;
        else if (ret == Z_DATA_ERROR) {
            r.res = REJECT;
            r.msg = zs.msg ? zs.msg : "?";
        } else if (zs.avail_out == 0 && op >= cap) r.res = OVERFLOWED;
        else {
            r.res = REJECT;
            r.msg = "truncated";
        }
        return r;
    }
};

// ---- the test -------------------------------------------------------------------

struct Stats {
    std::map<std::string, uint64_t> c;
    void add(const std::string &k, uint64_t v = 1) { c[k] += v; }
};

struct Shared {
    std::vector<Seed> seeds;
    std::string out_dir;
    std::atomic<uint64_t> done{0};
    std::mutex mutex;
    Stats stats;
    uint64_t total = 0;
};

struct Worker {
    Shared &sh;
    Rng rng;
    Candidate cand;
    Zlib zl;
    Stats st;
    Bytes zout, cout_, sbuf, sgot;
    std::map<std::string, int> saved;
    bool last_accept = false;
    std::string last_desc;

    Worker(Shared &s, uint64_t seed) : sh(s), rng(seed), zout(kCap + 64), cout_(kCap + 64) {}

    void save(const std::string &cat, const Bytes &data)
    {
        st.add("DISAGREE:" + cat);
        if (sh.out_dir.empty() || saved[cat] >= 20) return;
        std::string path = sh.out_dir + "/" + cat + "-" + std::to_string(rng.next() & 0xffffff) + ".bin";
        std::ofstream(path, std::ios::binary).write(reinterpret_cast<const char *>(data.data()), std::streamsize(data.size()));
        saved[cat]++;
    }

#ifndef INFLATE_DIFF_STOCK
    // The streaming decoder against zlib: same acceptance, same bytes, same
    // length. Every call sees the input window the reader guarantees (the
    // lookahead for its limits, or what is left). A block larger than the
    // output buffer may be rejected when zlib accepts the stream; with a
    // buffer that holds every block, that is not allowed.
    void stream_case(const Bytes &s, const Result &z)
    {
        if (z.res == OVERFLOWED) return;
        const bool roomy = !rng.chance(20);
        const size_t room = roomy ? kCap + 64 : 1 + rng.below(rng.chance(50) ? 600 : 70000);
        const size_t capacity = DeflateStream::window + room;
        const size_t stop_out = rng.chance(15) ? 0 : 1 + rng.below(rng.chance(50) ? 200 : 40000);
        const size_t stop_in = rng.chance(15) ? 0 : 1 + rng.below(rng.chance(50) ? 40 : 20000);
        const size_t lookahead = DeflateStream::input_needed(capacity, stop_in);
        // Exact-size copy, so a sanitizer sees reads past the end of the input.
        const Bytes exact(s);
        Bytes &buf = sbuf, &got = sgot;
        got.clear();
        if (buf.size() < capacity) buf.resize(capacity);
        DeflateStream ds(cand.d);
        ds.begin();
        size_t pos = 0;
        bool final = false, error = false;
        for (int calls = 0; !final && !error; ++calls) {
            const size_t n = std::min(s.size() - pos, lookahead);
            const auto status = ds.decode(exact.data() + pos, n, buf.data(), capacity, stop_out, stop_in);
            if (status == DeflateStream::Status::error) {
                error = true;
                break;
            }
            got.insert(got.end(), ds.data(), ds.data() + ds.size());
            pos += ds.advance();
            final = status == DeflateStream::Status::final;
            if (calls > 4 * int(s.size()) + 16) abort(); // no progress
        }
        const bool za = z.res == ACCEPT;
        st.add(std::string("stream:") + (final ? "accept" : "reject"));
        if (final && !za) save("stream-candidate-only", s);
        else if (!final && za && roomy) save("stream-zlib-only", s);
        else if (!final && za) st.add("stream:block-too-large");
        else if (final) {
            if (pos != z.in) save("stream-consumed", s);
            else if (got.size() != z.out || memcmp(got.data(), zout.data(), got.size()) != 0) save("stream-bytes", s);
            else st.add("stream:both-accept");
        }
    }
#endif

    void compare_raw(const Bytes &s, const std::string &kind)
    {
        Result z = zl.run(zl.raw, s.data(), s.size(), zout.data(), kCap + 1, nullptr, 0);
        if (z.res == ACCEPT && z.out > kCap) z.res = OVERFLOWED;
        size_t used = 0, produced = 0;
        // Exact-size copies let a sanitizer see reads past the end of the input.
        const Bytes exact(s);
        const int rc = cand.raw(exact.data(), exact.size(), cout_.data(), kCap, &used, &produced);
        const bool ca = rc == 0, za = z.res == ACCEPT;
        last_accept = za;
        last_desc = std::string("zlib ") + (za ? "accepts" : z.res == OVERFLOWED ? "overflow" : "rejects (" + z.msg + ")") +
                    ", candidate " + (ca ? "accepts" : "rejects");
        st.add("raw:" + kind);
        if (za && ca) {
            if (used != z.in) save("raw-consumed-" + kind, s);
            else if (produced != z.out || memcmp(zout.data(), cout_.data(), produced) != 0) save("raw-bytes-" + kind, s);
            else st.add("raw:both-accept");
        } else if (za != ca) {
            // Re-run with a fresh decoder to rule out state carried between cases.
            Candidate fresh;
            size_t u2, p2;
            const bool fa = fresh.raw(s.data(), s.size(), cout_.data(), kCap, &u2, &p2) == 0;
            save(std::string(za ? "raw-zlib-only-" : "raw-candidate-only-") + (fa == ca ? "" : "state-") + kind, s);
            st.add(std::string("detail:") + (za ? "zlib-only: " : "candidate-only, zlib says: ") +
                   (z.res == OVERFLOWED ? std::string("overflow") : z.res == ACCEPT ? "accept" : z.msg));
        } else {
            st.add("raw:both-reject");
            st.add("zlib-error:" + (z.res == OVERFLOWED ? std::string("overflow") : z.msg));
        }
        if (za) gzip_cases(s, z);
#ifndef INFLATE_DIFF_STOCK
        stream_case(s, z);
#endif
        if (rng.permille(20)) { // zlib against itself under streaming input and output
            Result c = zl.run(zl.raw, s.data(), s.size(), zout.data(), kCap + 1, &rng, rng.chance(50) ? 3 : 700);
            if (c.res == ACCEPT && c.out > kCap) c.res = OVERFLOWED;
            if ((c.res == ACCEPT) != (z.res == ACCEPT) || (c.res == ACCEPT && c.in != z.in)) {
                st.add("zlib-chunking-differs");
            }
        }
    }

    // BGZF and gzip framing around a stream zlib accepts, with trailer variants.
    void gzip_cases(const Bytes &s, const Result &z)
    {
        if (z.out > kCap) return;
        Bytes plain(zout.begin(), zout.begin() + std::ptrdiff_t(z.out));
        const int variants = rng.chance(50) ? 1 : 3;
        for (int v = 0; v < variants; v++) {
            Bytes m;
            size_t header;
            const int kind = rng.range(0, 3);
            if (kind == 0) {
                const uint8_t h[18] = {31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 'B', 'C', 2, 0, 0, 0};
                m.assign(h, h + 18);
                header = 18;
            } else {
                const uint8_t h[10] = {31, 139, 8, 0, 0, 0, 0, 0, 0, 3};
                m.assign(h, h + 10);
                if (kind == 2) {
                    m[3] = 8;
                    const char *name = "reads.fq";
                    m.insert(m.end(), name, name + 9);
                } else if (kind == 3) {
                    m[3] = 1;
                }
                header = m.size();
            }
            m.insert(m.end(), s.begin(), s.end());
            uint32_t crc = uint32_t(crc32(0, plain.data(), uInt(plain.size())));
            uint32_t isize = uint32_t(plain.size());
            const int t = rng.range(0, 99);
            std::string tag = "ok";
            size_t drop = 0, extra = 0;
            if (t < 55) {
            } else if (t < 65) {
                crc ^= 1u << rng.below(32);
                tag = "crc";
            } else if (t < 75) {
                isize += uint32_t(rng.range(-2, 2));
                if (isize == plain.size()) isize++;
                tag = "isize";
            } else if (t < 83) {
                drop = size_t(rng.range(1, 8));
                tag = "short-trailer";
            } else if (t < 91) {
                extra = size_t(rng.range(1, 30));
                tag = "trailing";
            } else {
                isize = uint32_t(rng.next());
                tag = "isize-random";
            }
            for (int i = 0; i < 4; i++) m.push_back(uint8_t(crc >> (8 * i)));
            for (int i = 0; i < 4; i++) m.push_back(uint8_t(isize >> (8 * i)));
            m.resize(m.size() - std::min(drop, m.size() - header));
            for (size_t i = 0; i < extra; i++) m.push_back(uint8_t(rng.next()));
            if (kind == 0 && m.size() >= 18) {
                const unsigned bsize = unsigned(m.size() - 1) & 0xffff;
                m[16] = uint8_t(bsize);
                m[17] = uint8_t(bsize >> 8);
            }
            compare_gzip(m, header, "gzip-" + tag + (kind == 0 ? "-bgzf" : ""));
        }
    }

    void compare_gzip(const Bytes &m, size_t header, const std::string &kind)
    {
        st.add("gzip:" + kind);
        Result z = zl.run(zl.gz, m.data(), m.size(), zout.data(), kCap + 1, nullptr, 0);
        const bool za = z.res == ACCEPT && z.in == m.size() && z.out <= kCap;
        if (m.size() < 18) return;
        const uint32_t isize = gzip_little32(m.data() + m.size() - 4);
        if (isize > kCap) {
            st.add("gzip:skipped-size-above-cap");
            if (za) save("gzip-accepted-above-cap-" + kind, m);
            return;
        }
        Candidate &c = cand;
        const Bytes exact(m);
        // The output buffer has exactly the size in the trailer when that is small.
        std::unique_ptr<uint8_t[]> small(isize <= 65536 ? new uint8_t[isize ? isize : 1] : nullptr);
        uint8_t *dest = small ? small.get() : cout_.data();
        const bool ca = gzip_member_decode(
            [&c](const void *in, size_t n, void *out, size_t cap, size_t *used, size_t *produced) {
                return c.raw(in, n, out, cap, used, produced) == 0;
            },
            exact.data(), exact.size(), header, dest, isize);
        if (za && ca) {
            if (z.out != isize || memcmp(zout.data(), dest, isize) != 0) save("gzip-bytes-" + kind, m);
            else st.add("gzip:both-accept");
        } else if (za != ca) {
            save(std::string(za ? "gzip-zlib-only-" : "gzip-candidate-only-") + kind, m);
        } else {
            st.add("gzip:both-reject");
        }
    }

    Bytes pick_seed(int *origin)
    {
        const Seed &s = sh.seeds[rng.below(sh.seeds.size())];
        *origin = s.origin;
        return s.stream;
    }

    void one_case()
    {
        Bytes s;
        std::string kind;
        t_lit_modes = t_dist_modes = t_pre_modes = 0;
        const int k = rng.range(0, 99);
        if (k < 40) {
            s = grammar_stream(rng);
            kind = "grammar";
            if (rng.chance(12)) {
                mutate(rng, s);
                kind = "grammar-mutated";
            }
        } else if (k < 68) {
            int origin;
            s = pick_seed(&origin);
            kind = origin == 2 ? "real-bgzf" : origin == 3 ? "real-fastq" : "synthetic";
            if (rng.chance(90)) {
                mutate(rng, s);
                kind += "-mutated";
            } else {
                kind += "-clean";
            }
        } else if (k < 80) {
            int origin;
            if (rng.chance(50)) s = grammar_stream(rng);
            else s = pick_seed(&origin);
            if (!s.empty()) {
                s.resize(rng.below(s.size()));
                if (!s.empty() && rng.chance(30)) s.back() &= uint8_t(0xff >> rng.range(1, 7));
            }
            kind = "truncated";
        } else if (k < 86) {
            int o1, o2;
            Bytes a = pick_seed(&o1), b = pick_seed(&o2);
            Bytes ga = grammar_stream(rng);
            if (rng.chance(50)) a = ga;
            s.assign(a.begin(), a.begin() + std::ptrdiff_t(rng.below(a.size() + 1)));
            size_t from = rng.below(b.size() + 1);
            s.insert(s.end(), b.begin() + std::ptrdiff_t(from), b.end());
            kind = "spliced";
        } else if (k < 88) {
            s.resize(rng.below(64));
            for (auto &x : s) x = uint8_t(rng.next());
            kind = "random";
        } else {
            s = grammar_stream(rng);
            kind = "grammar-clean";
        }
        if (s.size() > (1u << 20)) s.resize(1u << 20);
        compare_raw(s, kind);
        if (kind.rfind("grammar", 0) == 0) {
            const char *outcome = last_accept ? "accept" : "reject";
            for (int i = 0; i < 12; i++) {
                if (t_lit_modes >> i & 1) st.add("cov:litlen-mode" + std::to_string(i) + ":" + outcome);
                if (t_dist_modes >> i & 1) st.add("cov:offset-mode" + std::to_string(i) + ":" + outcome);
                if (t_pre_modes >> i & 1) st.add("cov:precode-mode" + std::to_string(i) + ":" + outcome);
            }
        }
    }


    // Streams that exercise each place where an unmodified libdeflate accepts
    // something zlib rejects, and the neighbouring cases both must accept.
    void directed()
    {
        t_exact = true;
        Rng r(99);
        auto lens = [](int n, std::initializer_list<std::pair<int, int>> set) {
            std::vector<uint8_t> v(n, 0);
            for (auto &p : set) v[p.first] = uint8_t(p.second);
            return v;
        };
        auto stored = [](Bits &b, bool final, int len, uint32_t nlen_field = 0x10000) {
            b.put(final, 1);
            b.put(0, 2);
            b.align();
            b.put(uint32_t(len), 16);
            b.put(nlen_field == 0x10000 ? (~uint32_t(len) & 0xffff) : nlen_field, 16);
            for (int i = 0; i < len; i++) b.v.push_back(uint8_t(i * 7 + 1));
        };
        // A dynamic block with explicit code lengths; `body` writes the symbols.
        auto dynamic = [&](Bits &b, bool final, int nlen, int ndist, std::vector<uint8_t> ll, std::vector<uint8_t> dl, auto body) {
            ll.resize(nlen);
            dl.resize(ndist);
            dynamic_header(b, r, final, nlen, ndist, ll, dl);
            Code lit, dist;
            lit.len = ll;
            dist.len = dl;
            lit.assign();
            dist.assign();
            body(b, lit, dist);
        };
        auto sym = [](Bits &b, const Code &c, int s) { b.huff(c.code[s], c.len[s]); };
        auto run = [&](const char *name, Bits &b) {
            Bytes v = b.finish();
            compare_raw(v, "directed");
            printf("directed %-34s %s\n", name, last_desc.c_str());
        };
        auto two = lens(257, {{0, 1}, {256, 1}});
        auto lit_eob = [&](Bits &b, const Code &l, const Code &) {
            sym(b, l, 0);
            sym(b, l, 256);
        };
        { // HDIST above 30 after an empty stored block, and as the first block
            Bits b; stored(b, false, 0); dynamic(b, true, 257, 31, two, lens(31, {{0, 1}, {1, 1}}), lit_eob); run("hdist31-later-block", b);
            Bits c; dynamic(c, true, 257, 31, two, lens(31, {{0, 1}, {1, 1}}), lit_eob); run("hdist31-first-block", c);
            Bits d; dynamic(d, true, 257, 32, two, lens(32, {{0, 1}, {1, 1}}), lit_eob); run("hdist32", d);
            Bits e; dynamic(e, true, 257, 30, two, lens(30, {{0, 1}, {29, 1}}), lit_eob); run("hdist30-valid", e);
        }
        { // HLIT above 286
            Bits a; dynamic(a, true, 287, 1, lens(287, {{0, 1}, {256, 1}}), lens(1, {{0, 1}}), lit_eob); run("hlit287", a);
            Bits b; dynamic(b, true, 288, 1, lens(288, {{0, 1}, {256, 1}}), lens(1, {{0, 1}}), lit_eob); run("hlit288", b);
            Bits c; dynamic(c, true, 286, 30, lens(286, {{0, 1}, {256, 1}}), lens(30, {{0, 1}, {1, 1}}), lit_eob); run("hlit286-hdist30-valid", c);
        }
        { // fixed code symbols 286 and 287, and distance symbols 30 and 31
            for (int ls : {285, 286, 287}) {
                Bits b; b.put(1, 1); b.put(1, 2);
                sym(b, fixed_lit(), 'a'); sym(b, fixed_lit(), ls); sym(b, fixed_dist(), 0); sym(b, fixed_lit(), 256);
                run(("fixed-length-symbol-" + std::to_string(ls)).c_str(), b);
            }
            for (int ds : {29, 30, 31}) {
                Bits b; stored(b, false, 40000);
                b.put(1, 1); b.put(1, 2);
                sym(b, fixed_lit(), 257); sym(b, fixed_dist(), ds); b.put(ds == 29 ? 8191 : 0, 13); sym(b, fixed_lit(), 256);
                run(("fixed-distance-symbol-" + std::to_string(ds) + "-far").c_str(), b);
            }
            Bits b; b.put(1, 1); b.put(1, 2);
            sym(b, fixed_lit(), 'a'); sym(b, fixed_lit(), 257); sym(b, fixed_dist(), 30); b.put(0, 13); sym(b, fixed_lit(), 256);
            run("fixed-distance-symbol-30-near", b);
        }
        { // empty and single-codeword offset codes
            auto ll = lens(258, {{'a', 1}, {256, 2}, {257, 2}});
            for (int with_match = 0; with_match < 2; with_match++) {
                Bits b;
                dynamic(b, true, 258, 1, ll, lens(1, {}), [&](Bits &b, const Code &l, const Code &) {
                    sym(b, l, 'a');
                    if (with_match) { sym(b, l, 257); b.put(0, 1); }
                    sym(b, l, 256);
                });
                run(with_match ? "empty-offset-code-match" : "empty-offset-code-literals", b);
            }
            for (int bit = 0; bit < 2; bit++) {
                Bits b;
                dynamic(b, true, 258, 1, ll, lens(1, {{0, 1}}), [&](Bits &b, const Code &l, const Code &) {
                    sym(b, l, 'a'); sym(b, l, 257); b.put(bit, 1); sym(b, l, 256);
                });
                run(bit ? "single-offset-codeword-bit1" : "single-offset-codeword-bit0", b);
            }
            Bits c;
            dynamic(c, true, 258, 2, ll, lens(2, {{1, 1}}), [&](Bits &b, const Code &l, const Code &) {
                sym(b, l, 'a'); sym(b, l, 257); b.put(0, 1); sym(b, l, 256);
            });
            run("single-offset-codeword-symbol1", c);
            Bits d;
            dynamic(d, true, 258, 1, ll, lens(1, {{0, 2}}), [&](Bits &b, const Code &l, const Code &) { sym(b, l, 'a'); sym(b, l, 256); });
            run("single-offset-codeword-len2", d);
        }
        { // single-codeword litlen code
            for (int bit = 0; bit < 2; bit++) {
                Bits b;
                dynamic(b, true, 257, 1, lens(257, {{256, 1}}), lens(1, {{0, 1}}), [&](Bits &b, const Code &, const Code &) { b.put(bit, 1); });
                run(bit ? "single-litlen-eob-bit1" : "single-litlen-eob-bit0", b);
            }
            Bits c;
            dynamic(c, true, 257, 1, lens(257, {{'a', 1}}), lens(1, {{0, 1}}), [&](Bits &b, const Code &, const Code &) { b.put(0, 8); });
            run("single-litlen-literal-no-eob", c);
            Bits d;
            dynamic(d, true, 257, 1, lens(257, {{256, 2}}), lens(1, {{0, 1}}), [&](Bits &b, const Code &, const Code &) { b.put(0, 8); });
            run("single-litlen-eob-len2", d);
        }
        { // missing end-of-block, incomplete and oversubscribed codes
            Bits a; dynamic(a, true, 257, 1, lens(257, {{0, 1}, {1, 1}}), lens(1, {{0, 1}}), [&](Bits &b, const Code &l, const Code &) { sym(b, l, 0); sym(b, l, 1); b.put(0, 16); });
            run("no-end-of-block-code", a);
            Bits b; dynamic(b, true, 257, 1, lens(257, {{0, 2}, {1, 2}, {256, 2}}), lens(1, {{0, 1}}), [&](Bits &b, const Code &l, const Code &) { sym(b, l, 0); sym(b, l, 256); });
            run("incomplete-litlen-3-codewords", b);
            Bits c; dynamic(c, true, 257, 2, two, lens(2, {{0, 2}, {1, 2}}), lit_eob);
            run("incomplete-offset-2-codewords", c);
            Bits d; dynamic(d, true, 257, 1, lens(257, {{0, 1}, {1, 1}, {256, 1}}), lens(1, {{0, 1}}), [&](Bits &b, const Code &, const Code &) { b.put(0, 8); });
            run("oversubscribed-litlen", d);
            Bits e; dynamic(e, true, 257, 2, two, lens(2, {{0, 1}, {1, 1}, {1, 1}}), lit_eob);
            run("complete-offset-2-codewords-len1", e);
        }
        { // precode: empty, one codeword, repeat at the start, repeat past the end
            Bits b; b.put(1, 1); b.put(2, 2); b.put(0, 5); b.put(0, 5); b.put(0, 4);
            for (int i = 0; i < 4; i++) b.put(0, 3);
            for (int i = 0; i < 400; i++) b.put(0, 1);
            run("precode-empty", b);
            Bits c; c.put(1, 1); c.put(2, 2); c.put(0, 5); c.put(0, 5); c.put(15, 4);
            for (int i = 0; i < 19; i++) c.put(PERM[i] == 8 ? 1 : 0, 3);
            for (int i = 0; i < 258; i++) c.put(0, 1);
            run("precode-single-codeword", c);
            Bits d; d.put(1, 1); d.put(2, 2); d.put(0, 5); d.put(0, 5); d.put(0, 4);
            for (int i = 0; i < 4; i++) d.put(PERM[i] == 16 || PERM[i] == 17 ? 1 : 0, 3);
            d.huff(0, 1); d.put(0, 2); // symbol 16 first
            for (int i = 0; i < 300; i++) d.put(0, 1);
            run("repeat-16-at-start", d);
            Bits e; e.put(1, 1); e.put(2, 2); e.put(0, 5); e.put(0, 5); e.put(0, 4);
            for (int i = 0; i < 4; i++) e.put(PERM[i] == 18 || PERM[i] == 16 ? 1 : 0, 3);
            // symbols: 16 has code 0, 18 has code 1
            e.huff(1, 1); e.put(127, 7); e.huff(1, 1); e.put(127, 7);
            for (int i = 0; i < 20; i++) e.put(0, 1);
            run("repeat-18-past-the-end", e);
        }
        { // other block-level errors, and a clean fixed block
            Bits a; a.put(1, 1); a.put(0, 2); a.align(); a.put(1, 16); a.put(0, 16); a.v.push_back(0);
            run("stored-length-mismatch", a);
            Bits b; b.put(1, 1); b.put(3, 2); b.put(0, 8);
            run("block-type-3", b);
            Bits c; c.put(1, 1); c.put(1, 2); sym(c, fixed_lit(), 'a'); sym(c, fixed_lit(), 257); sym(c, fixed_dist(), 1); sym(c, fixed_lit(), 256);
            run("distance-too-far-back", c);
            Bits d; d.put(1, 1); d.put(1, 2); sym(d, fixed_lit(), 'a'); sym(d, fixed_lit(), 257); sym(d, fixed_dist(), 0); sym(d, fixed_lit(), 256);
            run("fixed-clean-match", d);
        }
        t_exact = false;
    }

    void run(uint64_t n)
    {
        for (uint64_t i = 0; i < n; i++) {
            one_case();
            if ((i & 0xffff) == 0xffff) {
                uint64_t d = sh.done += 0x10000;
                if (d % (1u << 21) == 0) fprintf(stderr, "%llu / %llu cases\n", (unsigned long long)d, (unsigned long long)sh.total);
            }
        }
    }
};

bool read_bgzf_members(const std::string &path, size_t count, Rng &rng, std::vector<Seed> &out)
{
    FILE *f = fopen(path.c_str(), "rb");
    if (!f) return false;
    fseek(f, 0, SEEK_END);
    const long size = ftell(f);
    std::vector<long> offsets;
    long pos = 0;
    uint8_t hdr[18];
    // Walk the member chain, keeping every nth offset.
    while (pos + 18 <= size) {
        fseek(f, pos, SEEK_SET);
        if (fread(hdr, 1, 18, f) != 18 || hdr[0] != 31 || hdr[1] != 139 || hdr[12] != 'B') break;
        offsets.push_back(pos);
        pos += long(hdr[16] | (hdr[17] << 8)) + 1;
        if (offsets.size() > 4000000) break;
    }
    for (size_t i = 0; i < count && !offsets.empty(); i++) {
        long off = offsets[(i * offsets.size()) / count + rng.below(std::max<size_t>(1, offsets.size() / count))];
        fseek(f, off, SEEK_SET);
        if (fread(hdr, 1, 18, f) != 18) break;
        size_t msize = size_t(hdr[16] | (hdr[17] << 8)) + 1;
        Bytes m(msize);
        fseek(f, off, SEEK_SET);
        if (fread(m.data(), 1, msize, f) != msize || msize < 26) continue;
        out.push_back({Bytes(m.begin() + 18, m.end() - 8), 2});
    }
    fclose(f);
    return true;
}

} // namespace

int main(int argc, char **argv)
{
    uint64_t cases = 1000000, seed = 1;
    int threads = 1;
    size_t members = 300;
    std::vector<std::string> bgzf_files, fastq_files;
    Shared sh;
    for (int i = 1; i < argc; i++) {
        std::string a = argv[i];
        auto val = [&]() -> std::string { return i + 1 < argc ? argv[++i] : ""; };
        if (a == "--cases") cases = strtoull(val().c_str(), nullptr, 10);
        else if (a == "--threads") threads = atoi(val().c_str());
        else if (a == "--seed") seed = strtoull(val().c_str(), nullptr, 10);
        else if (a == "--out") sh.out_dir = val();
        else if (a == "--bgzf") bgzf_files.push_back(val());
        else if (a == "--fastq") fastq_files.push_back(val());
        else if (a == "--members") members = size_t(atoi(val().c_str()));
        else {
            fprintf(stderr, "usage: %s [--cases N] [--threads T] [--seed S] [--out DIR] [--bgzf FILE]... [--fastq FILE.gz]... [--members N]\n", argv[0]);
            return 2;
        }
    }
    if (threads < 1 || threads > 4) {
        fprintf(stderr, "threads must be 1 to 4\n");
        return 2;
    }

    Rng seed_rng(seed * 7919 + 13);
    for (int i = 0; i < 260; i++) {
        Bytes payload = synthetic_payload(seed_rng);
        sh.seeds.push_back({zlib_deflate(seed_rng, payload), 0});
        sh.seeds.push_back({libdeflate_deflate(seed_rng, payload), 1});
    }
    for (auto &f : bgzf_files) {
        if (!read_bgzf_members(f, members, seed_rng, sh.seeds)) {
            fprintf(stderr, "cannot read %s\n", f.c_str());
            return 2;
        }
    }
    // Real FASTQ text, compressed afresh by zlib and libdeflate at random settings.
    for (auto &f : fastq_files) {
        gzFile g = gzopen(f.c_str(), "rb");
        if (!g) {
            fprintf(stderr, "cannot read %s\n", f.c_str());
            return 2;
        }
        Bytes text(8u << 20);
        text.resize(size_t(std::max(0, gzread(g, text.data(), unsigned(text.size())))));
        gzclose(g);
        for (size_t i = 0; i < 40 && text.size() > 1000; i++) {
            size_t len = std::min<size_t>(text.size() / 2, 200 + seed_rng.below(300000));
            size_t at = seed_rng.below(text.size() - len);
            Bytes chunk(text.begin() + std::ptrdiff_t(at), text.begin() + std::ptrdiff_t(at + len));
            sh.seeds.push_back({zlib_deflate(seed_rng, chunk), 3});
            sh.seeds.push_back({libdeflate_deflate(seed_rng, chunk), 3});
        }
    }
    size_t real = 0;
    for (auto &s : sh.seeds) real += s.origin >= 2;
    fprintf(stderr, "seed corpus: %zu streams (%zu real BGZF members)\n", sh.seeds.size(), real);

    sh.total = cases;
    {
        Worker w(sh, 12345);
        w.directed();
        for (auto &kv : w.st.c)
            if (kv.first.rfind("DISAGREE:", 0) == 0) printf("%-60s %llu\n", kv.first.c_str(), (unsigned long long)kv.second);
    }
    std::vector<std::unique_ptr<Worker>> workers;
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; t++) workers.emplace_back(new Worker(sh, seed * 1000003 + uint64_t(t) * 7919 + 1));
    for (int t = 0; t < threads; t++) {
        uint64_t n = cases / uint64_t(threads) + (uint64_t(t) < cases % uint64_t(threads));
        pool.emplace_back([&, t, n] { workers[t]->run(n); });
    }
    for (auto &th : pool) th.join();

    Stats total;
    for (auto &w : workers)
        for (auto &kv : w->st.c) total.add(kv.first, kv.second);
    uint64_t disagreements = 0;
    for (auto &kv : total.c) {
        printf("%-60s %llu\n", kv.first.c_str(), (unsigned long long)kv.second);
        if (kv.first.rfind("DISAGREE:", 0) == 0) disagreements += kv.second;
    }
    printf("cases %llu threads %d seed %llu disagreements %llu\n", (unsigned long long)cases, threads,
           (unsigned long long)seed, (unsigned long long)disagreements);
    return disagreements ? 1 : 0;
}
