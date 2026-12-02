#pragma once

// Exact-read table construction, shared by tools/exact_table and the aligner's
// builder mode (BWAOPT_EXACT_TABLE_BUILD, exact_table_builder.h).
//
// The table byte of a read that equals the reference at a position and strand
// comes from the read's single-end SAM records: the runner-up score (XS) when
// its primary record is its own full-length exact match (CIGAR LENGTH M, NM 0,
// AS LENGTH) with MAPQ 60, XS at most 120 and no XA or SA tag, and the read has
// no secondary or supplementary record; otherwise 255. A read is generated for
// every window of LENGTH bases without a character other than A, C, G or T (in
// either case); other entries stay 255.
//
// A build job lists contig ranges:
//     length LENGTH
//     range CONTIG BEGIN END PREFIX
// The aligner's builder run writes PREFIX.raw (2 * (END - BEGIN) uncertified
// bytes) for each range, then JOB.built:
//     length LENGTH
//     run RUN                  a random identifier of the run
//     options OPTIONS          the run's options fingerprint
//     pac_hash HASH            the hash of the index's reference bases
//     range CONTIG BEGIN END OFFSET READS ELIGIBLE RAW_HASH PREFIX
// with the contig's offset in the index, the number of reads generated, the
// number of uncertified eligible entries and the content hash of PREFIX.raw.
// Read names are table indices, 2 * (OFFSET + position) + strand, so one
// certificate log covers every range of a job; the run adds "#run=RUN" to it.
// `exact_table certify-job` writes PREFIX.bin and PREFIX.bin.meta for every
// range, then the job's manifest, which assemble reads:
//     length LENGTH
//     run RUN
//     options OPTIONS
//     pac_hash HASH
//     range CONTIG BEGIN END OFFSET READS BIN_HASH META_HASH PREFIX
#include <algorithm>
#include <charconv>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

namespace exact_table_build {

constexpr uint8_t absent = 255;
constexpr uint64_t maximum_runner_up = 120;

inline uint64_t number(std::string_view s)
{
    uint64_t value;
    auto end = s.data() + s.size();
    auto result = std::from_chars(s.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end)
        throw std::runtime_error("invalid nonnegative integer: " + std::string(s));
    return value;
}

inline char complement(char c)
{
    switch (c) {
    case 'A': return 'T';
    case 'C': return 'G';
    case 'G': return 'C';
    case 'T': return 'A';
    default: return 'N';
    }
}

inline std::string_view field(std::string_view &remainder)
{
    auto tab = remainder.find('\t');
    auto result = remainder.substr(0, tab);
    remainder.remove_prefix(tab == std::string_view::npos ? remainder.size() : tab + 1);
    return result;
}

// A table read: its contig, position and strand, the read length and the
// CIGAR of a full-length match ("LENGTHM").
struct TableRead {
    std::string_view contig;
    uint64_t pos;
    bool rev;
    size_t length;
    std::string_view exact_cigar;
};

// The table byte given by the read's primary SAM record; `remaining` starts at
// RNAME.
inline uint8_t primary_byte(uint64_t flag, std::string_view remaining, const TableRead &read)
{
    const auto name = field(remaining);
    const auto start = number(field(remaining));
    const auto mapq = number(field(remaining));
    const auto cigar = field(remaining);
    for (int skip = 0; skip < 5; ++skip) field(remaining);
    bool xa = false, sa = false, nm_zero = false, as_exact = false;
    uint64_t xs = absent;
    while (!remaining.empty()) {
        const auto tag = field(remaining);
        if (tag.substr(0, 5) == "XS:i:") xs = number(tag.substr(5));
        if (tag.substr(0, 5) == "AS:i:") as_exact = number(tag.substr(5)) == read.length;
        xa |= tag.substr(0, 5) == "XA:Z:";
        sa |= tag.substr(0, 5) == "SA:Z:";
        nm_zero |= tag == "NM:i:0";
    }
    if (!(flag & 4) && name == read.contig && start == read.pos + 1 && !!(flag & 16) == read.rev &&
        cigar == read.exact_cigar && nm_zero && as_exact && mapq == 60 && xs <= maximum_runner_up && !xa && !sa)
        return uint8_t(xs);
    return absent;
}

// The table byte of read `id` from all of its SAM records (lines ending in
// '\n'): 255 when it has a secondary or supplementary record.
inline uint8_t read_byte(std::string_view records, uint64_t id, const TableRead &read)
{
    uint8_t table = absent;
    bool primary = false, extra = false;
    while (!records.empty()) {
        const size_t newline = records.find('\n');
        std::string_view remaining = records.substr(0, newline);
        records.remove_prefix(newline == std::string_view::npos ? records.size() : newline + 1);
        if (number(field(remaining)) != id) throw std::runtime_error("SAM record of another read");
        const auto flag = number(field(remaining));
        if (flag & 0x900) {
            extra = true;
            continue;
        }
        if (primary) throw std::runtime_error("multiple primary SAM records");
        primary = true;
        table = primary_byte(flag, remaining, read);
    }
    if (!primary) throw std::runtime_error("missing primary SAM record " + std::to_string(id));
    return extra ? absent : table;
}

// valid[pos - begin]: the window of `length` bases at pos lies inside `bases`
// and holds only A, C, G and T.
inline std::vector<char> valid_windows(std::string_view bases, size_t length, size_t begin, size_t end)
{
    std::vector<char> ok(end - begin, 0);
    size_t ambiguous = 0;
    const size_t stop = std::min(bases.size(), end + length - 1);
    for (size_t i = begin; i < stop; ++i) {
        ambiguous += complement(bases[i]) == 'N';
        if (i >= begin + length) ambiguous -= complement(bases[i - length]) == 'N';
        if (i + 1 >= begin + length) ok[i + 1 - length - begin] = ambiguous == 0;
    }
    return ok;
}

// 64-bit hash of a byte string, in the construction of exact_minindex::pac_hash,
// as 16 hexadecimal digits. It identifies the files of a build, so that a stale
// or damaged file is not used.
inline std::string content_hash(const uint8_t *p, size_t n)
{
    uint64_t h = 0x9e3779b97f4a7c15ULL ^ uint64_t(n);
    size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        uint64_t word;
        memcpy(&word, p + i, 8);
        h = (h ^ word) * 0x100000001b3ULL;
        h ^= h >> 29;
    }
    for (; i < n; ++i) h = ((h ^ p[i]) * 0x100000001b3ULL) ^ (h >> 29);
    char buf[17];
    snprintf(buf, sizeof buf, "%016llx", (unsigned long long)h);
    return buf;
}

inline std::string content_hash(const std::string &s)
{
    return content_hash(reinterpret_cast<const uint8_t *>(s.data()), s.size());
}

inline void publish(const uint8_t *bytes, size_t size, const std::string &out)
{
    const std::string partial = out + ".partial";
    {
        std::ofstream file(partial, std::ios::binary);
        file.write(reinterpret_cast<const char *>(bytes), size);
        file.close();
        if (!file) throw std::runtime_error("cannot write " + partial);
    }
    if (std::rename(partial.c_str(), out.c_str()) != 0) throw std::runtime_error("cannot publish " + out);
}

inline void publish_text(const std::string &text, const std::string &out)
{
    publish(reinterpret_cast<const uint8_t *>(text.data()), text.size(), out);
}

// A whole file, or false when it cannot be read.
inline bool read_file(const std::string &path, std::string &data)
{
    std::ifstream in(path, std::ios::binary);
    if (!in) return false;
    std::ostringstream buffer;
    buffer << in.rdbuf();
    if (in.bad()) return false;
    data = buffer.str();
    return true;
}

struct Range {
    std::string contig, prefix;
    uint64_t begin = 0, end = 0;
    // JOB.built and the manifest
    uint64_t offset = 0, reads = 0;
    // JOB.built
    uint64_t eligible = 0;
    std::string raw_hash;
    // the manifest
    std::string bin_hash, meta_hash;
};

// A job file, JOB.built or a job manifest.
enum class JobFile { job, built, certified };

struct Job {
    size_t length = 0;
    std::string run, options, pac_hash;   // JOB.built and the manifest
    std::vector<Range> ranges;
};

inline bool plain_token(const std::string &s)
{
    return !s.empty() && s.find_first_of(" \t\r\n") == std::string::npos;
}

inline Job read_job(const std::string &path, JobFile kind)
{
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path);
    Job job;
    std::string line;
    const auto invalid = [&] { return std::runtime_error("invalid line in " + path + ": " + line); };
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream words(line);
        std::string key, value;
        words >> key;
        if (key == "length" && !job.length) {
            if (!(words >> value)) throw invalid();
            job.length = number(value);
            if (job.length < 32 || job.length > 1000) throw std::runtime_error("invalid read length in " + path);
        } else if (kind != JobFile::job && key == "run" && job.run.empty()) {
            if (!(words >> job.run)) throw invalid();
        } else if (kind != JobFile::job && key == "options" && job.options.empty()) {
            if (!(words >> job.options)) throw invalid();
        } else if (kind != JobFile::job && key == "pac_hash" && job.pac_hash.empty()) {
            if (!(words >> job.pac_hash)) throw invalid();
        } else if (key == "range") {
            Range r;
            std::string begin, end, offset, reads, eligible;
            bool ok = static_cast<bool>(words >> r.contig >> begin >> end);
            if (kind == JobFile::built)
                ok = ok && (words >> offset >> reads >> eligible >> r.raw_hash);
            else if (kind == JobFile::certified)
                ok = ok && (words >> offset >> reads >> r.bin_hash >> r.meta_hash);
            if (!ok || !(words >> r.prefix)) throw invalid();
            r.begin = number(begin);
            r.end = number(end);
            if (kind != JobFile::job) {
                r.offset = number(offset);
                r.reads = number(reads);
            }
            if (kind == JobFile::built) r.eligible = number(eligible);
            if (r.begin >= r.end) throw std::runtime_error("empty range in " + path + ": " + line);
            job.ranges.push_back(r);
        } else {
            throw invalid();
        }
        std::string extra;
        if (words >> extra) throw invalid();
    }
    if (in.bad()) throw std::runtime_error("cannot read " + path);
    if (!job.length || job.ranges.empty()) throw std::runtime_error(path + " lists no length or no range");
    if (kind != JobFile::job && (job.run.empty() || job.options.empty() || job.pac_hash.empty()))
        throw std::runtime_error(path + " does not name its run, options and reference");
    return job;
}

// JOB.built (kind built) or the manifest (kind certified).
inline std::string job_text(const Job &job, JobFile kind)
{
    std::string text = "length " + std::to_string(job.length) + "\nrun " + job.run + "\noptions " + job.options +
                       "\npac_hash " + job.pac_hash + "\n";
    for (const Range &r : job.ranges) {
        text += "range " + r.contig + ' ' + std::to_string(r.begin) + ' ' + std::to_string(r.end) + ' ' +
                std::to_string(r.offset) + ' ' + std::to_string(r.reads) + ' ';
        if (kind == JobFile::built) text += std::to_string(r.eligible) + ' ' + r.raw_hash;
        else text += r.bin_hash + ' ' + r.meta_hash;
        text += ' ' + r.prefix + '\n';
    }
    return text;
}

// A FASTA file read through a private read-only mapping. A record is a header
// line starting with '>' (its name ends at the first space or tab) and the
// lines up to the next header; its bases are those lines without the newlines,
// with lower-case letters in upper case.
class Fasta {
public:
    struct Record {
        std::string name;
        size_t begin, end;   // the record's sequence lines in the file
    };

    explicit Fasta(const std::string &path)
    {
        const int fd = open(path.c_str(), O_RDONLY);
        struct stat st;
        if (fd < 0 || fstat(fd, &st) != 0 || !S_ISREG(st.st_mode)) {
            if (fd >= 0) close(fd);
            throw std::runtime_error("cannot open FASTA " + path);
        }
        size_ = st.st_size;
        if (size_) {
            void *map = mmap(nullptr, size_, PROT_READ, MAP_PRIVATE, fd, 0);
            if (map == MAP_FAILED) {
                close(fd);
                throw std::runtime_error("cannot map FASTA " + path);
            }
            data_ = static_cast<const char *>(map);
            madvise(map, size_, MADV_SEQUENTIAL);
        }
        close(fd);
        if (!size_ || data_[0] != '>') throw std::runtime_error("expected a FASTA header at the start of " + path);
        for (size_t at = 0; at < size_;) {
            const char *eol = static_cast<const char *>(memchr(data_ + at, '\n', size_ - at));
            const size_t line_end = eol ? eol - data_ : size_;
            std::string_view header(data_ + at + 1, line_end - at - 1);
            Record r{std::string(header.substr(0, header.find_first_of(" \t"))), std::min(line_end + 1, size_), size_};
            // The next header: a '>' at the start of a line.
            size_t next = r.begin;
            for (;;) {
                const char *gt = next < size_ ? static_cast<const char *>(memchr(data_ + next, '>', size_ - next)) : nullptr;
                if (!gt) break;
                next = gt - data_;
                if (data_[next - 1] == '\n') {
                    r.end = next;
                    break;
                }
                ++next;
            }
            records_.push_back(r);
            at = r.end;
        }
        for (size_t i = 0; i < records_.size(); ++i)
            for (size_t j = 0; j < i; ++j)
                if (records_[i].name == records_[j].name)
                    throw std::runtime_error("FASTA record name " + records_[i].name + " occurs twice");
    }
    ~Fasta()
    {
        if (data_) munmap(const_cast<char *>(data_), size_);
    }
    Fasta(const Fasta &) = delete;
    Fasta &operator=(const Fasta &) = delete;

    const Record *find(const std::string &name) const
    {
        for (const Record &r : records_)
            if (r.name == name) return &r;
        return nullptr;
    }

    uint64_t length(const Record &r) const
    {
        uint64_t n = r.end - r.begin;
        for (const char *p = data_ + r.begin, *stop = data_ + r.end;
             (p = static_cast<const char *>(memchr(p, '\n', stop - p))); ++p)
            --n;
        return n;
    }

    std::string bases(const Record &r) const
    {
        std::string s;
        s.reserve(r.end - r.begin);
        for (size_t at = r.begin; at < r.end;) {
            const char *eol = static_cast<const char *>(memchr(data_ + at, '\n', r.end - at));
            const size_t line_end = eol ? eol - data_ : r.end;
            s.append(data_ + at, line_end - at);
            at = line_end + 1;
        }
        for (char &c : s)
            if (c >= 'a' && c <= 'z') c -= 'a' - 'A';
        return s;
    }

private:
    const char *data_ = nullptr;
    size_t size_ = 0;
    std::vector<Record> records_;
};

}  // namespace exact_table_build
