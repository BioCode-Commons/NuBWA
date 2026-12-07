#include "bam_encode.h"

#include <algorithm>
#include <cerrno>
#include <charconv>
#include <climits>
#include <cstdlib>
#include <string>
#include <string_view>
#include <unordered_map>

namespace {

void put_le(char *out, uint64_t value, unsigned bytes)
{
    for (unsigned i = 0; i < bytes; ++i)
        out[i] = value >> (8 * i);
}

void reserve(kstring_t *out, size_t extra)
{
    const size_t needed = out->l + extra;
    if (needed <= out->m) return;
    const size_t capacity = std::max(needed, out->m * 2);
    auto *data = static_cast<char *>(realloc(out->s, capacity));
    if (!data) bam_fatal("could not allocate a record buffer");
    out->s = data;
    out->m = capacity;
}

char *append(kstring_t *out, size_t size)
{
    reserve(out, size);
    char *dst = out->s + out->l;
    out->l += size;
    return dst;
}

void append_le(kstring_t *out, uint64_t value, unsigned bytes)
{
    put_le(append(out, bytes), value, bytes);
}

void put_tag(kstring_t *out, const char tag[2], char type)
{
    char *dst = append(out, 3);
    dst[0] = tag[0];
    dst[1] = tag[1];
    dst[2] = type;
}

void put_string(kstring_t *out, const char tag[2], char type, std::string_view value)
{
    put_tag(out, tag, type);
    char *dst = append(out, value.size() + 1);
    memcpy(dst, value.data(), value.size());
    dst[value.size()] = '\0';
}

struct IntegerType {
    char code;
    unsigned bytes;
    int64_t min, max;
};

constexpr IntegerType integer_types[] = {
    {'c', 1, INT8_MIN, INT8_MAX}, {'C', 1, 0, UINT8_MAX},
    {'s', 2, INT16_MIN, INT16_MAX}, {'S', 2, 0, UINT16_MAX},
    {'i', 4, INT32_MIN, INT32_MAX}, {'I', 4, 0, UINT32_MAX}
};

const IntegerType *smallest_type(int64_t min, int64_t max, bool is_signed, bool array)
{
    for (size_t i = is_signed ? 0 : 1; i < std::size(integer_types); i += 2) {
        const auto &type = integer_types[i];
        // htslib's array widening skips C at exactly 255.
        if (min >= type.min && max <= type.max && !(array && type.code == 'C' && max == 255))
            return &type;
    }
    return nullptr;
}

[[noreturn]] void bad_comment(const char *name)
{
    bam_fatal("invalid -C auxiliary field for read %s", name);
}

void put_array(kstring_t *out, const char *tag, const char *value, const char *end,
               const char *name)
{
    const char code = *value++;
    const IntegerType *type = nullptr;
    for (const auto &candidate : integer_types)
        if (candidate.code == code) type = &candidate;
    if (!type && code != 'f') bad_comment(name);

    const size_t start = out->l;
    put_tag(out, tag, 'B');
    char *header = append(out, 5);
    *header = code;
    uint32_t count = 0;
    int64_t min = 0, max = 0;
    const char *p = value;
    while (p < end) {
        if (*p++ != ',' || p == end || *p <= ' ' || count == UINT32_MAX) bad_comment(name);
        char *next;
        if (type) {
            errno = 0;
            const int64_t v = strtoll(p, &next, 10);
            if (errno || next == p) bad_comment(name);
            min = std::min(min, v);
            max = std::max(max, v);
            append_le(out, v, type->bytes);
        } else {
            const float v = strtod(p, &next);
            if (next == p) bad_comment(name);
            uint32_t bits;
            memcpy(&bits, &v, sizeof(bits));
            append_le(out, bits, 4);
        }
        p = next;
        ++count;
    }

    if (type && (min < type->min || max > type->max)) {
        type = smallest_type(min, max, min < 0, true);
        if (!type) bad_comment(name);
        out->s[start + 3] = type->code;
        out->l = start + 8;
        for (p = value; p < end;) {
            char *next;
            const int64_t v = strtoll(p + 1, &next, 10);
            append_le(out, v, type->bytes);
            p = next;
        }
    }
    put_le(out->s + start + 4, count, 4);
}

uint32_t cigar_op(uint32_t word, unsigned clip_op)
{
    const unsigned op = word & 15;
    // BWA's internal 3/4 are S/H. BAM encodes S/H as 4/5.
    return op < 3 ? word : (word & ~15U) | (clip_op ? clip_op + 1 : op + 1);
}

uint16_t bam_bin(int64_t pos, int64_t span)
{
    int64_t end = pos + span - 1;
    for (int shift = 14, offset = 4681; shift <= 26; shift += 3, offset >>= 3) {
        if ((pos >> shift) == (end >> shift))
            return offset + (pos >> shift);
    }
    return 0;
}

void write_u32(BamOutput &out, uint32_t value)
{
    char bytes[4];
    put_le(bytes, value, sizeof(bytes));
    out.write(bytes, sizeof(bytes));
}

} // namespace

BamReferenceIds bam_write_header(BamOutput &out, const bntseq_t &bns, const char *extra_header)
{
    char *text = nullptr;
    size_t length = 0;
    FILE *stream = open_memstream(&text, &length);
    if (!stream) bam_fatal("could not allocate a header stream");
    bwa_print_sam_hdr(&bns, extra_header, stream);
    if (fclose(stream) != 0 || length > INT32_MAX)
        bam_fatal("could not render the header");
    const std::unique_ptr<char, decltype(&free)> owned_text(text, free);

    std::vector<std::pair<std::string, uint32_t>> dictionary;
    std::unordered_map<std::string, int32_t> names, aliases;
    std::string_view remaining(text, length), hd;
    while (!remaining.empty()) {
        const size_t newline = remaining.find('\n');
        const auto line = remaining.substr(0, newline);
        remaining.remove_prefix(newline == std::string_view::npos ? remaining.size() : newline + 1);
        if (line.substr(0, 4) == "@HD\t" && hd.empty())
            hd = {line.data(), line.size() + (newline != std::string_view::npos)};
        if (line.substr(0, 3) != "@SQ") continue;
        if (line.substr(0, 4) != "@SQ\t") bam_fatal("invalid @SQ line");
        std::string name, alternate_names;
        uint32_t bases = 0;
        bool has_name = false, has_length = false;
        auto fields = line.substr(4);
        while (!fields.empty()) {
            const size_t tab = fields.find('\t');
            const auto field = fields.substr(0, tab);
            if (field.size() < 3 || field[2] != ':') bam_fatal("invalid @SQ field");
            if (field.substr(0, 3) == "SN:") {
                if (has_name) bam_fatal("duplicate @SQ name field");
                has_name = true;
                name = field.substr(3);
            }
            if (field.substr(0, 3) == "AN:") alternate_names = field.substr(3);
            if (field.substr(0, 3) == "LN:") {
                if (has_length) bam_fatal("duplicate @SQ length field");
                has_length = true;
                const auto number = field.substr(3);
                const auto end = number.data() + number.size();
                const auto parsed = std::from_chars(number.data(), end, bases);
                if (parsed.ec != std::errc{} || parsed.ptr != end || !bases)
                    bam_fatal("@SQ length must be between 1 and 4294967295");
            }
            fields.remove_prefix(tab == std::string_view::npos ? fields.size() : tab + 1);
        }
        if (name.empty() || !has_length)
            bam_fatal("missing @SQ name or length");
        constexpr std::string_view name_chars =
            "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz!#$%&+./:;?@^_|~-*=";
        if (name[0] == '*' || name[0] == '=' ||
            name.find_first_not_of(name_chars) != std::string::npos)
            bam_fatal("invalid @SQ name %s", name.c_str());
        const int32_t id = dictionary.size();
        if (!names.emplace(name, id).second) bam_fatal("duplicate @SQ name %s", name.c_str());
        dictionary.emplace_back(name, bases);
        std::string_view alternate(alternate_names);
        while (!alternate.empty()) {
            const size_t comma = alternate.find(',');
            aliases.emplace(alternate.substr(0, comma), id);
            alternate.remove_prefix(comma == std::string_view::npos ? alternate.size() : comma + 1);
        }
    }

    out.write("BAM\1", 4);
    write_u32(out, length);
    if (hd.empty()) out.write(text, length);
    else {
        // samtools places @HD first when rebuilding the header with its @PG.
        out.write(hd.data(), hd.size());
        out.write(text, hd.data() - text);
        const char *after_hd = hd.data() + hd.size();
        out.write(after_hd, text + length - after_hd);
    }
    write_u32(out, dictionary.size());
    for (const auto &ref : dictionary) {
        write_u32(out, ref.first.size() + 1);
        out.write(ref.first.c_str(), ref.first.size() + 1);
        write_u32(out, ref.second);
    }

    BamReferenceIds refs;
    refs.ids.resize(bns.n_seqs, -1);
    for (int i = 0; i < bns.n_seqs; ++i) {
        const auto name = bns.anns[i].name;
        const auto ref = names.find(name);
        if (ref != names.end()) refs.ids[i] = ref->second;
        else {
            const auto alias = aliases.find(name);
            if (alias != aliases.end()) refs.ids[i] = alias->second;
        }
    }
    return refs;
}

size_t bam_begin_record(kstring_t *out, const BamReferenceIds &references,
                        const bseq1_t &read, const mem_aln_t &aln, const mem_aln_t *mate,
                        int64_t tlen, int qb, int qe, unsigned clip_op, int64_t reference_span)
{
    const size_t name_size = strlen(read.name) + 1;
    const int64_t pos = aln.rid < 0 ? -1 : aln.pos;
    const int64_t mate_pos = mate && mate->rid >= 0 ? mate->pos : -1;
    if (name_size > 255 || pos > INT32_MAX || mate_pos > INT32_MAX ||
        tlen < INT32_MIN || tlen > INT32_MAX)
        bam_fatal("name or coordinate outside BAM range for read %s", read.name);

    const int32_t tid = pos >= 0 ? references.ids[aln.rid] : -1;
    const int32_t mtid = mate_pos >= 0 ? references.ids[mate->rid] : -1;
    const int n_cigar = aln.rid >= 0 ? aln.n_cigar : 0;
    unsigned flag = (aln.flag & 0xffff) | (aln.flag & 0x10000 ? 0x100 : 0);
    if (tid < 0 || !n_cigar) flag |= 4;
    const auto bin = bam_bin(pos, (flag & 4) ? 1 : std::max<int64_t>(reference_span, 1));
    const bool long_cigar = n_cigar > UINT16_MAX;
    const int length = qe - qb;
    const int packed_length = (static_cast<unsigned>(length) + 1) / 2;
    const int disk_cigar_count = long_cigar ? 2 : n_cigar;

    const size_t prefix = out->l ? 0 : sizeof(size_t);
    reserve(out, prefix + 36 + name_size + 4 * size_t(disk_cigar_count) + packed_length + length + 64);
    out->l += prefix;
    const size_t start = out->l;
    char *core = append(out, 36);
    put_le(core + 4, tid, 4);
    put_le(core + 8, pos, 4);
    put_le(core + 12, name_size | ((aln.rid >= 0 ? aln.mapq : 0) << 8) |
                      (uint32_t(bin) << 16), 4);
    put_le(core + 16, disk_cigar_count | (flag << 16), 4);
    put_le(core + 20, length, 4);
    put_le(core + 24, mtid, 4);
    put_le(core + 28, mate_pos, 4);
    put_le(core + 32, tlen, 4);
    memcpy(append(out, name_size), read.name, name_size);

    if (long_cigar) {
        if (reference_span >= (1 << 28) || length >= (1 << 28))
            bam_fatal("long CIGAR placeholder exceeds BAM range for read %s", read.name);
        append_le(out, (uint32_t(length) << 4) | 4, 4);
        append_le(out, (uint32_t(reference_span) << 4) | 3, 4);
    } else {
        char *cigar = append(out, 4 * size_t(n_cigar));
        for (int i = 0; i < n_cigar; ++i)
            put_le(cigar + 4 * i, cigar_op(aln.cigar[i], clip_op), 4);
    }

    char *sequence = append(out, packed_length);
    const auto *bases = reinterpret_cast<const unsigned char *>(read.seq);
    const unsigned char forward[] = {1, 2, 4, 8, 15};
    const unsigned char reverse[] = {8, 4, 2, 1, 15};
    if (aln.is_rev) {
        for (int i = 0; i + 1 < length; i += 2)
            sequence[i / 2] = (reverse[bases[qe - i - 1]] << 4) | reverse[bases[qe - i - 2]];
        if (length & 1) sequence[length / 2] = reverse[bases[qb]] << 4;
    } else {
        for (int i = 0; i + 1 < length; i += 2)
            sequence[i / 2] = (forward[bases[qb + i]] << 4) | forward[bases[qb + i + 1]];
        if (length & 1) sequence[length / 2] = forward[bases[qe - 1]] << 4;
    }
    char *qualities = append(out, length);
    if (!read.qual || (length == 1 && read.qual[qb] == '*'))
        memset(qualities, 0xff, length);
    else {
        for (int i = 0; i < length; ++i) {
            const unsigned char q = read.qual[aln.is_rev ? qe - 1 - i : qb + i];
            if (q < 33 || q > 126) bam_fatal("invalid QUAL character for read %s", read.name);
            qualities[i] = q - 33;
        }
    }
    return start;
}

void bam_end_record(kstring_t *out, size_t start, const mem_aln_t &aln,
                    unsigned clip_op, const char *name)
{
    if (aln.n_cigar > UINT16_MAX) {
        put_tag(out, "CG", 'B');
        append_le(out, 'I', 1);
        append_le(out, aln.n_cigar, 4);
        char *cigar = append(out, 4 * size_t(aln.n_cigar));
        for (int i = 0; i < aln.n_cigar; ++i)
            put_le(cigar + 4 * i, cigar_op(aln.cigar[i], clip_op), 4);
    }
    const size_t block_size = out->l - start - 4;
    if (block_size > INT32_MAX) bam_fatal("record too large for read %s", name);
    put_le(out->s + start, block_size, 4);
    const size_t batch_size = out->l - sizeof(size_t);
    memcpy(out->s, &batch_size, sizeof(batch_size));
}

void bam_put_int(kstring_t *out, const char tag[2], int64_t value)
{
    const auto *type = smallest_type(value, value, value < 0, false);
    if (!type) bam_fatal("integer auxiliary value outside BAM range");
    put_tag(out, tag, type->code);
    append_le(out, value, type->bytes);
}

void bam_put_string(kstring_t *out, const char tag[2], const char *value)
{
    put_string(out, tag, 'Z', value);
}

void bam_put_float(kstring_t *out, const char tag[2], float value)
{
    uint32_t bits;
    memcpy(&bits, &value, sizeof(bits));
    put_tag(out, tag, 'f');
    append_le(out, bits, 4);
}

void bam_put_comment(kstring_t *out, const char *comment, const char *name, bool followed_by_tag)
{
    if (followed_by_tag && (!*comment || comment[strlen(comment) - 1] == '\t'))
        bad_comment(name);
    for (const char *tag = comment; *tag;) {
        const char *end = strchr(tag, '\t');
        if (!end) end = tag + strlen(tag);
        if (end - tag < 5 || tag[2] != ':' || tag[4] != ':' || tag[0] < '!' || tag[1] < '!')
            bad_comment(name);
        const char *value = tag + 5;
        if (tag[3] != 'Z' && tag[3] != 'H' && value == end) bad_comment(name);
        char *next;
        switch (tag[3]) {
        case 'A': case 'a': case 'c': case 'C':
            put_tag(out, tag, 'A');
            append_le(out, *value, 1);
            break;
        case 'Z': case 'H':
            if (tag[3] == 'H' && ((end - value) & 1)) bad_comment(name);
            put_string(out, tag, tag[3], {value, size_t(end - value)});
            break;
        case 'i': case 'I': {
            errno = 0;
            // HTSlib starts parsing at the first byte and skips scalar suffixes.
            const int64_t number = *value == ' ' ? 0 : strtoll(value, &next, 10);
            if (errno || number < INT32_MIN || number > UINT32_MAX)
                bad_comment(name);
            if (*value == '-' && number == 0) {
                put_tag(out, tag, 'c');
                append_le(out, 0, 1);
            } else bam_put_int(out, tag, number);
            break;
        }
        case 'f': {
            const double number = strtod(value, &next);
            bam_put_float(out, tag, number);
            break;
        }
        case 'd': {
            const double number = strtod(value, &next);
            uint64_t bits;
            memcpy(&bits, &number, sizeof(bits));
            put_tag(out, tag, 'd');
            append_le(out, bits, 8);
            break;
        }
        case 'B':
            put_array(out, tag, value, end, name);
            break;
        default:
            bad_comment(name);
        }
        tag = *end ? end + 1 : end;
    }
}
