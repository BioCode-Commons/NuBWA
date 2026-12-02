#ifndef NUBWA_FASTQ_FAST_H
#define NUBWA_FASTQ_FAST_H

#include <cstddef>
#include <cstring>

#include <emmintrin.h>

// Recognizes, in place, the next record of ordinary FASTQ: one header line,
// one sequence line, a '+' line and one quality line of the same length, all
// complete inside the kstream buffer. It accepts only inputs on which
// kseq_read (kseq.h) succeeds, and then yields exactly what that function
// leaves in name, comment, seq and qual together with the stream position
// that function leaves behind. For anything else (a record that continues in
// the next refill, a missing newline, an empty line, a sequence or quality
// line of another length, a NUL byte, a FASTA record, a name that begins with
// white space) it returns false and the caller runs kseq_read from the same
// position.

struct FastqView {
    const unsigned char *name, *comment, *seq, *qual;
    size_t name_size, comment_size, seq_size; // the quality string has seq_size bytes
    int next;                                 // kstream begin after the record
};

namespace fastq_fast {

// The first byte of [p, nl] that isspace() accepts in the "C" locale; *nl is '\n'.
inline const unsigned char *first_space(const unsigned char *p, const unsigned char *nl)
{
    const __m128i nine = _mm_set1_epi8(9), four = _mm_set1_epi8(4), blank = _mm_set1_epi8(' ');
    while (nl - p >= 16) {
        const __m128i v = _mm_loadu_si128(reinterpret_cast<const __m128i *>(p));
        const __m128i d = _mm_sub_epi8(v, nine);
        const __m128i space = _mm_or_si128(_mm_cmpeq_epi8(v, blank), _mm_cmpeq_epi8(_mm_min_epu8(d, four), d));
        const unsigned mask = unsigned(_mm_movemask_epi8(space));
        if (mask) return p + __builtin_ctz(mask);
        p += 16;
    }
    while (!(*p == ' ' || unsigned(*p - 9) < 5u)) ++p;
    return p;
}

inline const unsigned char *find_newline(const unsigned char *p, const unsigned char *end)
{
    return static_cast<const unsigned char *>(std::memchr(p, '\n', size_t(end - p)));
}

// kseq_read's line reader drops one '\r' before the '\n' of a line of two or more bytes.
inline size_t line_size(const unsigned char *begin, const unsigned char *newline)
{
    size_t size = size_t(newline - begin);
    if (size > 1 && newline[-1] == '\r') --size;
    return size;
}

} // namespace fastq_fast

inline bool fastq_view(const unsigned char *buffer, int begin, int end, FastqView &view)
{
    using namespace fastq_fast;
    if (begin >= end || buffer[begin] != '@') return false;
    const unsigned char *limit = buffer + end;
    const unsigned char *name = buffer + begin + 1;
    if (name >= limit) return false;
    const unsigned char *header_end = find_newline(name, limit);
    if (!header_end) return false;
    const unsigned char *name_end = first_space(name, header_end);
    if (name_end == name) return false;
    const unsigned char *comment = name_end + 1;
    size_t comment_size = 0;
    if (name_end < header_end) comment_size = line_size(comment, header_end);

    const unsigned char *seq = header_end + 1;
    if (seq >= limit || *seq == '\n' || *seq == '>' || *seq == '+' || *seq == '@') return false;
    const unsigned char *seq_end = find_newline(seq, limit);
    if (!seq_end || seq_end + 1 >= limit || seq_end[1] != '+') return false;
    const size_t seq_size = line_size(seq, seq_end);

    const unsigned char *plus_end = find_newline(seq_end + 2, limit);
    if (!plus_end) return false;
    const unsigned char *qual = plus_end + 1;
    if (qual >= limit) return false;
    const unsigned char *qual_end = find_newline(qual, limit);
    if (!qual_end || line_size(qual, qual_end) != seq_size) return false;
    if (std::memchr(buffer + begin, 0, size_t(qual_end - (buffer + begin)))) return false;

    view.name = name;
    view.name_size = size_t(name_end - name);
    view.comment = comment;
    view.comment_size = comment_size;
    view.seq = seq;
    view.seq_size = seq_size;
    view.qual = qual;
    view.next = int(qual_end - buffer) + 1;
    return true;
}

#endif
