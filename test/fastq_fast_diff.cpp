// Differential test of the in-buffer FASTQ record scanner (src/fastq_fast.h)
// against kseq_read. Both parse the same fuzzed streams, delivered in refills
// of random sizes. Each record the scanner accepts must equal what kseq_read
// returns, trimmed and packed as bseq_read_one_packed does, and must leave the
// stream where kseq_read leaves it, so the two parsers are compared over whole
// streams in which accepted and declined records alternate.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "kseq.h"
#include "fastq_fast.h"

namespace {

struct Rng {
    uint64_t s;
    explicit Rng(uint64_t seed) : s(seed * 0x9e3779b97f4a7c15ull + 1) {}
    uint64_t next()
    {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        return s;
    }
    uint64_t below(uint64_t n) { return n ? next() % n : 0; }
    bool chance(int percent) { return int(below(100)) < percent; }
};

struct Source {
    const std::string *data;
    size_t pos = 0;
    Rng rng;
    int mode;
    Source(const std::string *d, uint64_t seed, int m) : data(d), rng(seed), mode(m) {}
};

int source_read(void *context, int, void *buffer, unsigned length)
{
    Source &s = *static_cast<Source *>(context);
    size_t want = length;
    if (s.mode == 1) want = 1 + s.rng.below(length);
    else if (s.mode == 2) want = 1 + s.rng.below(300);
    else if (s.mode == 3) want = s.rng.chance(50) ? length : 1 + s.rng.below(40);
    want = std::min(want, s.data->size() - s.pos);
    memcpy(buffer, s.data->data() + s.pos, want);
    s.pos += want;
    return int(want);
}

int dummy_read(int, void *, unsigned) { return 0; }

} // namespace

KSEQ_INIT(int, dummy_read)

namespace {

struct Record {
    int rc;
    std::string name, comment, seq, qual;
    bool operator==(const Record &o) const
    {
        return rc == o.rc && name == o.name && comment == o.comment && seq == o.seq && qual == o.qual;
    }
};

// What bseq_read_one_packed hands on, from kseq_read's result.
Record packed_from_kseq(kseq_t *ks, int64_t rc, bool copy_comment)
{
    Record r;
    r.rc = rc < 0 ? int(rc) : 0;
    if (rc < 0) return r;
    kstring_t &name = ks->name;
    if (name.l > 2 && name.s[name.l - 2] == '/' && isdigit(name.s[name.l - 1])) name.l -= 2, name.s[name.l] = 0;
    r.name = name.s;
    r.seq = ks->seq.s;
    r.qual = ks->qual.l ? ks->qual.s : "";
    r.comment = copy_comment && ks->comment.l ? ks->comment.s : "";
    return r;
}

std::string line_junk(Rng &rng, size_t n, bool allow_special)
{
    static const char plain[] = "ACGTNacgtn.!#$%&()*+,-/0123456789:;<=>?@ABCDEFGHIJ";
    std::string s;
    for (size_t i = 0; i < n; i++) {
        if (allow_special && rng.chance(3)) {
            static const char special[] = {'\r', ' ', '\t', '\v', '\f', '\0', '+', '@', '>', '\n', '/', '1'};
            s.push_back(special[rng.below(sizeof special)]);
        } else {
            s.push_back(plain[rng.below(sizeof plain - 1)]);
        }
    }
    return s;
}

std::string make_stream(Rng &rng, int style)
{
    std::string out;
    const int records = 1 + int(rng.below(60));
    for (int i = 0; i < records; i++) {
        const size_t len = 1 + rng.below(rng.chance(10) ? 400 : 160);
        const bool messy = style >= 1 && rng.chance(style == 1 ? 8 : 35);
        std::string name = "r" + std::to_string(rng.below(100000));
        if (rng.chance(30)) name += rng.chance(50) ? "/1" : "/2";
        if (messy && rng.chance(20)) name = line_junk(rng, rng.below(8), true);
        std::string comment;
        if (rng.chance(60)) comment = " " + std::string(rng.chance(50) ? "length=" : "") + std::to_string(len);
        if (messy && rng.chance(20)) comment = line_junk(rng, rng.below(10), true);
        std::string seq = line_junk(rng, len, messy && rng.chance(20));
        std::string qual = line_junk(rng, len, messy && rng.chance(20));
        std::string plus = rng.chance(50) ? "+" : "+" + name + comment;
        std::string eol = rng.chance(10) ? "\r\n" : "\n";
        if (messy && rng.chance(10)) qual.resize(rng.below(len + 3), 'F');
        std::string rec = "@" + name + comment + eol + seq + eol + plus + eol + qual + eol;
        if (messy && rng.chance(10)) rec.insert(rng.below(rec.size() + 1), "\n");
        if (messy && rng.chance(5)) rec.resize(rng.below(rec.size() + 1));
        if (messy && rng.chance(5)) rec = ">" + name + "\n" + seq + "\n";
        if (messy && rng.chance(5)) rec.replace(rng.below(rec.size()), 1, 1, char(rng.below(256)));
        out += rec;
    }
    if (rng.chance(15) && !out.empty()) out.pop_back();
    return out;
}

} // namespace

int main(int argc, char **argv)
{
    const long cases = argc > 1 ? atol(argv[1]) : 20000;
    const uint64_t seed = argc > 2 ? strtoull(argv[2], nullptr, 10) : 1;
    Rng rng(seed);
    long accepted = 0, declined = 0, failures = 0, records = 0;
    for (long c = 0; c < cases && failures < 10; c++) {
        const int style = int(rng.below(3));
        const std::string data = make_stream(rng, style);
        const int mode = int(rng.below(4));
        const bool strict = rng.chance(60), copy_comment = rng.chance(70);
        const uint64_t refill_seed = rng.next();

        // Reference: kseq_read alone.
        std::vector<Record> expected;
        {
            Source src(&data, refill_seed, mode);
            kseq_t *ks = kseq_init(0);
            ks->strict = strict;
            ks->f->read_context = &src;
            ks->f->read = source_read;
            for (;;) {
                const int64_t rc = kseq_read(ks);
                expected.push_back(packed_from_kseq(ks, rc, copy_comment));
                if (rc < 0 && (rc == -1 || strict || expected.size() > data.size() + 4)) break;
                if (rc < 0) break;
            }
            kseq_destroy(ks);
        }
        // The scanner where it accepts, kseq_read otherwise.
        std::vector<Record> actual;
        {
            Source src(&data, refill_seed, mode);
            kseq_t *ks = kseq_init(0);
            ks->strict = strict;
            ks->f->read_context = &src;
            ks->f->read = source_read;
            for (;;) {
                FastqView v;
                if (ks->last_char == 0 && fastq_view(ks->f->buf, ks->f->begin, ks->f->end, v)) {
                    Record r;
                    r.rc = 0;
                    size_t n = v.name_size;
                    if (n > 2 && v.name[n - 2] == '/' && unsigned(v.name[n - 1] - '0') < 10u) n -= 2;
                    r.name.assign(reinterpret_cast<const char *>(v.name), n);
                    r.seq.assign(reinterpret_cast<const char *>(v.seq), v.seq_size);
                    r.qual.assign(reinterpret_cast<const char *>(v.qual), v.seq_size);
                    if (copy_comment) r.comment.assign(reinterpret_cast<const char *>(v.comment), v.comment_size);
                    ks->f->begin = v.next;
                    actual.push_back(r);
                    accepted++;
                    continue;
                }
                const int64_t rc = kseq_read(ks);
                actual.push_back(packed_from_kseq(ks, rc, copy_comment));
                declined++;
                if (rc < 0) break;
            }
            kseq_destroy(ks);
        }
        records += long(expected.size());
        // Past the first error the non-strict parser may continue; both stop at the first negative result.
        if (expected.size() != actual.size() || !std::equal(expected.begin(), expected.end(), actual.begin())) {
            failures++;
            fprintf(stderr, "case %ld (seed %llu) differs: %zu vs %zu records, mode %d strict %d\n", c,
                    (unsigned long long) seed, expected.size(), actual.size(), mode, int(strict));
            for (size_t i = 0; i < std::min(expected.size(), actual.size()); i++)
                if (!(expected[i] == actual[i])) {
                    fprintf(stderr, "  record %zu: rc %d/%d name '%s'/'%s' seq '%s'/'%s'\n", i, expected[i].rc, actual[i].rc,
                            expected[i].name.c_str(), actual[i].name.c_str(), expected[i].seq.c_str(), actual[i].seq.c_str());
                    break;
                }
        }
    }
    printf("cases %ld records %ld scanner-accepted %ld kseq_read %ld failures %ld\n", cases, records, accepted, declined, failures);
    return failures ? 1 : 0;
}
