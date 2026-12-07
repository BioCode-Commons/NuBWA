// Builder for the exact-read table: for every start position and strand of a
// contig range, the single-end outcome of the read that equals the reference
// there. One byte per entry: the runner-up score (XS) when the read is
// eligible, 255 otherwise.
//
//   exact_table generate CONTIG.fa LENGTH BEGIN END
//       writes FASTA reads ">ID" (ID = 2 * position + strand) for every window
//       in [BEGIN, END) without N.
//   exact_table build CONTIG.fa LENGTH BEGIN END RAW.bin < SAM
//       reads the aligner's single-end SAM for those reads and writes
//       2 * (END - BEGIN) uncertified bytes.
//   exact_table certify RAW.bin BEGIN END CERT.log OUT.bin
//       after the aligner has exited, marks every read listed in its
//       certificate log (an extension lane failed the lane-independence
//       certificate) ineligible, and writes OUT.bin and OUT.bin.meta.
//   exact_table minindex INDEX_PREFIX OUT.minindex BITS
//       writes the optional minimizer index (2^BITS slots) that finds table
//       reads before seeding (BWAOPT_EXACT_TABLE_INDEX).
//
// Whole tables (tools/exact_table/build_table.sh runs these steps):
//   exact_table plan INDEX_PREFIX LENGTH RANGE_BASES JOB_BASES WORKDIR
//       splits the index contigs into ranges of RANGE_BASES and the ranges
//       into jobs of about JOB_BASES, and writes WORKDIR/job-NNNN.txt.
//   aligner builder mode (BWAOPT_EXACT_TABLE_BUILD=JOB, src/exact_table_builder.h)
//       generates, aligns and builds every range of a job in one run and
//       writes PREFIX.raw for each range and JOB.built.
//   exact_table certify-job JOB.built CERT.log JOB.certified
//       after the aligner has exited, certifies every range of the job as
//       certify does a range, writes PREFIX.bin and PREFIX.bin.meta, and then
//       the job's manifest JOB.certified.
//   exact_table verify-job JOB.certified
//       checks that a finished job's range files are those of its manifest.
//   exact_table assemble INDEX_PREFIX OUT.table JOB.certified...
//       writes the table and OUT.table.meta from jobs that cover the index.
//
// Eligible: primary maps back to its own position and strand, CIGAR LENGTH M,
// NM 0, AS LENGTH, MAPQ 60, XS at most 120, no XA or SA, and no secondary or
// supplementary record (src/exact_table_build.h).
#include <algorithm>
#include <charconv>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_set>
#include <vector>
#include <sys/file.h>
#include <sys/stat.h>
#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <unistd.h>
#include <deque>
#include "../../src/exact_minindex.h"
#include "../../src/exact_table_build.h"

namespace {
using exact_table_build::absent;
using exact_table_build::complement;
using exact_table_build::field;
using exact_table_build::number;

struct Contig {
    std::string name, bases;
    size_t length, begin, end;
    std::vector<char> ok;   // ok[pos - begin]: the window at pos has no N

    Contig(const char *fasta, size_t read_length, size_t b, size_t e) : length(read_length), begin(b), end(e)
    {
        std::ifstream input(fasta);
        std::string line;
        if (!std::getline(input, line) || line.empty() || line.front() != '>')
            throw std::runtime_error("expected one FASTA contig");
        name = line.substr(1, line.find_first_of(" \t", 1) - 1);
        while (std::getline(input, line)) {
            if (!line.empty() && line.front() == '>') throw std::runtime_error("expected one FASTA contig");
            for (char &c : line)
                if (c >= 'a' && c <= 'z') c -= 'a' - 'A';
            bases += line;
        }
        if (!input.eof() || length < 32 || length > 1000 || begin > end || end > bases.size())
            throw std::runtime_error("invalid FASTA, read length or range");
        ok = exact_table_build::valid_windows(bases, length, begin, end);
    }

    bool valid(size_t pos) const { return ok[pos - begin]; }

    void generate() const
    {
        std::string reverse(length, 'N');
        for (size_t pos = begin; pos < end; ++pos) {
            if (!valid(pos)) continue;
            for (int rev = 0; rev < 2; ++rev) {
                const char *source = bases.data() + pos;
                if (rev) {
                    std::transform(std::make_reverse_iterator(source + length),
                                   std::make_reverse_iterator(source), reverse.begin(), complement);
                    source = reverse.data();
                }
                std::cout << '>' << (pos * 2 + rev) << '\n';
                std::cout.write(source, length).put('\n');
            }
        }
        std::cout.flush();
        if (!std::cout) throw std::runtime_error("cannot write synthetic FASTA");
    }
};

class SamReader {
    std::string line;
    bool has_line = false;
    std::string exact_cigar;

    void next()
    {
        do {
            has_line = static_cast<bool>(std::getline(std::cin, line));
        } while (has_line && !line.empty() && line.front() == '@');
        if (!has_line && !std::cin.eof()) throw std::runtime_error("SAM read failure");
    }

public:
    explicit SamReader(size_t length) : exact_cigar(std::to_string(length) + "M") { next(); }

    uint8_t read(const Contig &contig, size_t pos, bool rev)
    {
        const uint64_t id = pos * 2 + rev;
        uint8_t table = absent;
        bool primary = false, extra = false;
        while (has_line) {
            std::string_view remaining(line);
            const auto read_id = number(field(remaining));
            if (read_id > id) break;
            if (read_id < id) throw std::runtime_error("unexpected or out-of-order SAM record");
            const auto flag = number(field(remaining));
            if (flag & 0x900) {
                extra = true;
                next();
                continue;
            }
            if (primary) throw std::runtime_error("multiple primary SAM records");
            primary = true;
            table = exact_table_build::primary_byte(flag, remaining, {contig.name, pos, rev, contig.length, exact_cigar});
            next();
        }
        if (!primary) throw std::runtime_error("missing primary SAM record " + std::to_string(id));
        return extra ? absent : table;
    }

    void finish() const
    {
        if (has_line) throw std::runtime_error("unexpected trailing SAM records");
    }
};

void publish(const std::vector<uint8_t> &bytes, const std::string &out)
{
    exact_table_build::publish(bytes.data(), bytes.size(), out);
}

// Uncertified bytes: one per entry of [BEGIN, END), from the aligner's SAM.
int build(const Contig &contig, const char *out)
{
    std::vector<uint8_t> bytes((contig.end - contig.begin) * 2, absent);
    SamReader sam(contig.length);
    size_t aligned = 0, eligible = 0;
    for (size_t pos = contig.begin; pos < contig.end; ++pos) {
        if (!contig.valid(pos)) continue;
        for (int rev = 0; rev < 2; ++rev) {
            const uint8_t value = sam.read(contig, pos, rev);
            ++aligned;
            eligible += value != absent;
            bytes[(pos - contig.begin) * 2 + rev] = value;
        }
    }
    sam.finish();
    publish(bytes, out);
    std::cout << "contig=" << contig.name << " begin=" << contig.begin << " end=" << contig.end
              << " entries=" << bytes.size() << " aligned=" << aligned << " eligible_uncertified=" << eligible
              << '\n';
    return 0;
}

// A finished aligner's certificate log: the reads with an extension lane that
// failed the lane-independence certificate, the run's options and reference
// hash, and for a builder run its identifier.
struct CertLog {
    std::unordered_set<uint64_t> uncertified;
    std::string options, pac_hash, run;
};

// False when the log does not exist: an aligner that extended nothing (every
// window holds N) never opens its log. The log must end with "#complete"
// (written at the aligner's normal exit) and must not change while read.
bool read_cert_log(const char *cert_log, CertLog &log)
{
    struct stat before, after;
    if (stat(cert_log, &before) != 0) return false;
    bool complete = false;
    {
        std::ifstream in(cert_log);
        std::string line;
        while (std::getline(in, line)) {
            if (line.empty()) continue;
            if (line.rfind("#options=", 0) == 0) log.options = line.substr(9);
            else if (line.rfind("#pac_hash=", 0) == 0) log.pac_hash = line.substr(10);
            else if (line.rfind("#run=", 0) == 0) log.run = line.substr(5);
            else if (line == "#complete") complete = true;
            else if (line[0] == '#') throw std::runtime_error("unknown log line " + line);
            else log.uncertified.insert(number(line));
        }
    }
    if (stat(cert_log, &after) != 0 || after.st_size != before.st_size || after.st_mtime != before.st_mtime)
        throw std::runtime_error("certificate log changed while it was read");
    if (!complete || log.options.empty() || log.pac_hash.empty())
        throw std::runtime_error("certificate log is incomplete");
    return true;
}

std::vector<uint8_t> read_raw(const std::string &raw, uint64_t begin, uint64_t end)
{
    std::ifstream in(raw, std::ios::binary);
    std::vector<uint8_t> bytes((end - begin) * 2);
    if (!in.read(reinterpret_cast<char *>(bytes.data()), bytes.size()) || in.peek() != EOF)
        throw std::runtime_error("raw table has the wrong size");
    return bytes;
}

std::string hash(const std::vector<uint8_t> &bytes)
{
    return exact_table_build::content_hash(bytes.data(), bytes.size());
}

// The .meta of a range whose aligner run had no certificate log.
const std::string meta_without_log = "options=\npac_hash=\ncomplete=0\nno_eligible_entries=1\n";

// A range whose aligner run had no certificate log: no entry may be eligible.
// Returns the .meta text.
std::string publish_without_log(const std::vector<uint8_t> &bytes, const std::string &cert_log, const std::string &out)
{
    for (uint8_t b : bytes)
        if (b != absent) throw std::runtime_error("cannot stat " + cert_log);
    publish(bytes, out);
    exact_table_build::publish_text(meta_without_log, out + ".meta");
    std::cout << "certified=" << out << " eligible=0 (no certificate log: no eligible entry)\n";
    return meta_without_log;
}

// Marks the logged reads (ids relative to the range's contig) ineligible.
// Returns the .meta text.
std::string publish_certified(std::vector<uint8_t> &bytes, uint64_t begin, uint64_t end, const CertLog &log,
                              const std::vector<uint64_t> &ids, const std::string &out)
{
    size_t rejected = 0, eligible = 0;
    for (uint64_t id : ids) {
        if (id < 2 * begin || id >= 2 * end) throw std::runtime_error("logged read outside the range");
        uint8_t &b = bytes[id - 2 * begin];
        rejected += b != absent;
        b = absent;
    }
    for (uint8_t b : bytes) eligible += b != absent;
    publish(bytes, out);
    const std::string meta = "options=" + log.options + "\npac_hash=" + log.pac_hash + "\ncomplete=1\n";
    exact_table_build::publish_text(meta, out + ".meta");
    std::cout << "certified=" << out << " eligible=" << eligible << " uncertified_reads=" << ids.size()
              << " uncertified_rejected=" << rejected << '\n';
    return meta;
}

// Applies a finished aligner's certificate log: every listed read becomes
// ineligible. Writes OUT and OUT.meta (the log's options and reference hash).
int certify(const char *raw, uint64_t begin, uint64_t end, const char *cert_log, const char *out)
{
    CertLog log;
    const bool have_log = read_cert_log(cert_log, log);
    if (!log.run.empty()) throw std::runtime_error("a builder run's certificate log: use certify-job");
    std::vector<uint8_t> bytes = read_raw(raw, begin, end);
    if (!have_log) {
        publish_without_log(bytes, cert_log, out);
        return 0;
    }
    const std::vector<uint64_t> ids(log.uncertified.begin(), log.uncertified.end());
    publish_certified(bytes, begin, end, log, ids, out);
    return 0;
}

// certify for every range of a builder job, with the job's one certificate
// log (read names are table indices). Each range gets the bytes and the meta
// that certify gives that range aligned on its own: a range without reads
// gets the meta of a run without a log. The raw files and the log must be
// those of the run that wrote JOB.built. Writes the job's manifest last.
int certify_job(const char *built, const char *cert_log, const char *manifest)
{
    using exact_table_build::JobFile;
    exact_table_build::Job job = exact_table_build::read_job(built, JobFile::built);
    CertLog log;
    const bool have_log = read_cert_log(cert_log, log);
    if (have_log && (log.run != job.run || log.options != job.options || log.pac_hash != job.pac_hash))
        throw std::runtime_error(std::string(cert_log) + " is not the log of the run that wrote " + built);
    const size_t n = job.ranges.size();
    std::vector<std::vector<uint64_t>> ids(n);
    for (size_t i = 1; i < n; ++i)
        if (job.ranges[i].offset + job.ranges[i].begin < job.ranges[i - 1].offset + job.ranges[i - 1].end)
            throw std::runtime_error("job ranges overlap or are not in index order");
    for (uint64_t id : log.uncertified) {
        const uint64_t g = id >> 1;
        size_t lo = 0, hi = n;   // the last range starting at or before g
        while (hi - lo > 1) {
            const size_t mid = (lo + hi) / 2;
            (job.ranges[mid].offset + job.ranges[mid].begin <= g ? lo : hi) = mid;
        }
        const auto &r = job.ranges[lo];
        if (g < r.offset + r.begin || g >= r.offset + r.end) throw std::runtime_error("logged read outside the job's ranges");
        ids[lo].push_back(id - 2 * r.offset);
    }
    for (size_t i = 0; i < n; ++i) {
        auto &r = job.ranges[i];
        std::vector<uint8_t> bytes = read_raw(r.prefix + ".raw", r.begin, r.end);
        if (hash(bytes) != r.raw_hash) throw std::runtime_error(r.prefix + ".raw is not the file of this run");
        std::string meta;
        if (r.reads == 0) meta = publish_without_log(bytes, cert_log, r.prefix + ".bin");
        else if (!have_log) throw std::runtime_error("cannot stat " + std::string(cert_log));
        else meta = publish_certified(bytes, r.begin, r.end, log, ids[i], r.prefix + ".bin");
        r.bin_hash = hash(bytes);
        r.meta_hash = exact_table_build::content_hash(meta);
    }
    exact_table_build::publish_text(exact_table_build::job_text(job, JobFile::certified), manifest);
    return 0;
}

// A range of a job manifest: its .bin and .bin.meta, which must be the files
// that certify-job wrote.
std::vector<uint8_t> certified_range(const exact_table_build::Range &r, const std::string &manifest, std::string &meta)
{
    std::ifstream in(r.prefix + ".bin", std::ios::binary);
    std::vector<uint8_t> bytes((r.end - r.begin) * 2);
    if (!in.read(reinterpret_cast<char *>(bytes.data()), bytes.size()) || in.peek() != EOF || hash(bytes) != r.bin_hash ||
        !exact_table_build::read_file(r.prefix + ".bin.meta", meta) ||
        exact_table_build::content_hash(meta) != r.meta_hash)
        throw std::runtime_error(r.prefix + ".bin or its .meta is not the file listed in " + manifest);
    return bytes;
}

// Whether a finished job's files are those of its manifest (the builder
// script's test before it keeps a job).
int verify_job(const char *manifest)
{
    const auto job = exact_table_build::read_job(manifest, exact_table_build::JobFile::certified);
    std::string meta;
    for (const auto &r : job.ranges) certified_range(r, manifest, meta);
    std::cout << "verified=" << manifest << " ranges=" << job.ranges.size() << '\n';
    return 0;
}

// Index contigs from INDEX_PREFIX.ann: name, offset and length.
struct IndexContig {
    std::string name;
    uint64_t offset, length;
};

std::vector<IndexContig> index_contigs(const std::string &prefix, uint64_t &l_pac)
{
    std::ifstream ann(prefix + ".ann");
    std::string line;
    uint64_t n_seqs = 0;
    {
        if (!std::getline(ann, line)) throw std::runtime_error("cannot read " + prefix + ".ann");
        std::istringstream head(line);
        if (!(head >> l_pac >> n_seqs)) throw std::runtime_error("invalid " + prefix + ".ann");
    }
    std::vector<IndexContig> contigs;
    for (uint64_t i = 0; i < n_seqs; ++i) {
        std::string names, coords, gi;
        IndexContig c;
        uint64_t ambs;
        if (!std::getline(ann, names) || !std::getline(ann, coords)) throw std::runtime_error("truncated .ann");
        std::istringstream a(names), b(coords);
        if (!(a >> gi >> c.name) || !(b >> c.offset >> c.length >> ambs)) throw std::runtime_error("invalid .ann");
        if (c.offset != (contigs.empty() ? 0 : contigs.back().offset + contigs.back().length))
            throw std::runtime_error("index contigs are not contiguous");
        contigs.push_back(c);
    }
    if (contigs.empty() || contigs.back().offset + contigs.back().length != l_pac)
        throw std::runtime_error("index contigs do not cover l_pac");
    return contigs;
}

// Ranges of RANGE_BASES positions over every index contig, grouped into jobs
// of about JOB_BASES positions: WORKDIR/job-NNNN.txt, with range outputs
// WORKDIR/r-NNNNNN. Prints the job files.
int plan(const char *prefix, uint64_t length, uint64_t range_bases, uint64_t job_bases, const std::string &workdir)
{
    if (length < 32 || length > 1000 || !range_bases || !job_bases) throw std::runtime_error("invalid plan arguments");
    if (!exact_table_build::plain_token(workdir)) throw std::runtime_error("invalid work directory " + workdir);
    uint64_t l_pac = 0;
    const auto contigs = index_contigs(prefix, l_pac);
    std::string text;
    uint64_t in_job = 0, ranges = 0, jobs = 0;
    auto close_job = [&] {
        if (text.empty()) return;
        char name[32];
        snprintf(name, sizeof name, "/job-%04llu.txt", (unsigned long long)++jobs);
        exact_table_build::publish_text("length " + std::to_string(length) + "\n" + text, workdir + name);
        std::cout << workdir << name << '\n';
        text.clear();
        in_job = 0;
    };
    for (const auto &c : contigs) {
        if (!exact_table_build::plain_token(c.name)) throw std::runtime_error("contig name with a blank: " + c.name);
        for (uint64_t b = 0; b < c.length; b += range_bases) {
            const uint64_t e = std::min(c.length, b + range_bases);
            char out[32];
            snprintf(out, sizeof out, "/r-%06llu", (unsigned long long)++ranges);
            text += "range " + c.name + ' ' + std::to_string(b) + ' ' + std::to_string(e) + ' ' + workdir + out + '\n';
            in_job += e - b;
            if (in_job >= job_bases) close_job();
        }
    }
    close_job();
    return 0;
}

// The hash of INDEX_PREFIX.pac, as the aligner computes it (pac_hash).
std::string index_pac_hash(const std::string &prefix, uint64_t l_pac)
{
    std::vector<uint8_t> pac(l_pac / 4 + 1);
    std::ifstream in(prefix + ".pac", std::ios::binary);
    if (!in.read(reinterpret_cast<char *>(pac.data()), pac.size())) throw std::runtime_error("cannot read .pac");
    return exact_minindex::pac_hash(pac.data(), l_pac);
}

void sync_file(const std::string &path)
{
    const int fd = open(path.c_str(), O_RDONLY);
    const bool ok = fd >= 0 && fsync(fd) == 0;
    if (fd >= 0) close(fd);
    if (!ok) throw std::runtime_error("cannot sync " + path);
}

// The whole table from the manifests of builder jobs, whose ranges must cover
// every index contig once: 2 * l_pac bytes in index order, and OUT.meta with
// the read length, the jobs' options fingerprint, the reference hash, alt=0
// and the index contigs. Every job must have been built from the index's
// reference bases with the same read length and options, and every range
// file must be the one its manifest lists.
//
// The old OUT.meta is removed before OUT is replaced, and the new OUT.meta is
// published last, with the directory synced after each step, so OUT is never
// on disk with the .meta of another build, also after a power loss. An
// exclusive lock on OUT.lock, a file kept next to the table (opened for
// writing, as NFS byte-range locks need), keeps assemble runs into OUT apart.
int assemble(const char *prefix, const std::string &out, const std::vector<std::string> &manifests)
{
    using exact_table_build::JobFile;
    uint64_t l_pac = 0;
    const auto contigs = index_contigs(prefix, l_pac);
    const std::string pac_hash = index_pac_hash(prefix, l_pac);
    std::map<std::string, const IndexContig *> by_name;
    for (const auto &c : contigs) by_name[c.name] = &c;
    struct Listed {
        exact_table_build::Range range;
        std::string manifest, options;
    };
    std::vector<Listed> ranges;
    size_t length = 0;
    std::string options;
    for (const auto &path : manifests) {
        const auto job = exact_table_build::read_job(path, JobFile::certified);
        if (length && job.length != length) throw std::runtime_error("jobs of different read lengths");
        if (!options.empty() && job.options != options) throw std::runtime_error("jobs built with different options");
        if (job.pac_hash != pac_hash)
            throw std::runtime_error(path + " was built from other reference bases than " + prefix);
        length = job.length;
        options = job.options;
        for (const auto &r : job.ranges) {
            const auto it = by_name.find(r.contig);
            if (it == by_name.end() || it->second->offset != r.offset || r.end > it->second->length)
                throw std::runtime_error("range " + r.prefix + " does not match the index");
            ranges.push_back({r, path, job.options});
        }
    }
    std::sort(ranges.begin(), ranges.end(), [](const auto &a, const auto &b) {
        return a.range.offset + a.range.begin < b.range.offset + b.range.begin;
    });
    const std::string lock_path = out + ".lock";
    const int lock_fd = open(lock_path.c_str(), O_RDWR | O_CREAT | O_CLOEXEC, 0666);
    if (lock_fd < 0 || flock(lock_fd, LOCK_EX) != 0) throw std::runtime_error("cannot lock " + lock_path);
    const size_t slash = out.find_last_of('/');
    const std::string dir = slash == std::string::npos ? "." : slash == 0 ? "/" : out.substr(0, slash);
    const int dir_fd = open(dir.c_str(), O_RDONLY | O_DIRECTORY | O_CLOEXEC);
    if (dir_fd < 0) throw std::runtime_error("cannot open " + dir);
    const auto sync_dir = [&] {
        // Some network file systems do not implement fsync() for directories; the files were synced.
        if (fsync(dir_fd) != 0 && errno != EINVAL && errno != ENOTSUP && errno != EOPNOTSUPP && errno != ENOSYS)
            throw std::runtime_error("cannot sync " + dir + ": " + std::strerror(errno));
    };
    const std::string partial = out + ".partial", meta_partial = out + ".meta.partial";
    {
        std::ofstream file(partial, std::ios::binary);
        uint64_t covered = 0;
        std::string meta;
        for (const auto &l : ranges) {
            const auto &r = l.range;
            if (r.offset + r.begin != covered) throw std::runtime_error("ranges do not cover the index once at " + r.prefix);
            covered = r.offset + r.end;
            const std::vector<uint8_t> bytes = certified_range(r, l.manifest, meta);
            if (meta != meta_without_log && meta != "options=" + l.options + "\npac_hash=" + pac_hash + "\ncomplete=1\n")
                throw std::runtime_error(r.prefix + ".bin.meta does not name the job's options and reference");
            file.write(reinterpret_cast<const char *>(bytes.data()), bytes.size());
        }
        if (covered != l_pac) throw std::runtime_error("ranges do not cover the index");
        file.close();
        if (!file) throw std::runtime_error("cannot write " + partial);
    }
    std::string text = "read_length=" + std::to_string(length) + "\noptions=" + options + "\npac_hash=" + pac_hash + "\nalt=0\n";
    for (const auto &c : contigs) text += "contig=" + c.name + ' ' + std::to_string(c.length) + '\n';
    {
        std::ofstream meta(meta_partial, std::ios::binary);
        meta << text;
        meta.close();
        if (!meta) throw std::runtime_error("cannot write " + meta_partial);
    }
    sync_file(partial);
    sync_file(meta_partial);
    const std::string meta_path = out + ".meta";
    if (unlink(meta_path.c_str()) != 0 && errno != ENOENT) throw std::runtime_error("cannot remove " + meta_path);
    sync_dir();
    if (std::rename(partial.c_str(), out.c_str()) != 0) throw std::runtime_error("cannot publish " + out);
    sync_dir();
    // Test hook: stop between the table and its .meta, as a crash there would.
    if (const char *e = getenv("EXACT_TABLE_ASSEMBLE_STOP_TEST"); e && !strcmp(e, "1")) _exit(3);
    if (std::rename(meta_partial.c_str(), meta_path.c_str()) != 0) throw std::runtime_error("cannot publish " + meta_path);
    sync_dir();
    close(dir_fd);
    close(lock_fd);
    std::cout << "table=" << out << " entries=" << 2 * l_pac << " ranges=" << ranges.size() << '\n';
    return 0;
}
}

// Minimizer index over the forward reference of an index prefix (.pac, .ann):
// every window of W consecutive canonical 32-mers contributes all its
// minimum-hash k-mers. Keys seen at more than one position are MULTI.
int minindex(const char *prefix, const char *out, uint32_t bits)
{
    namespace mi = exact_minindex;
    int64_t l_pac = 0;
    {
        std::ifstream ann(std::string(prefix) + ".ann");
        if (!(ann >> l_pac) || l_pac <= mi::K) throw std::runtime_error("cannot read l_pac from .ann");
    }
    std::vector<uint8_t> pac(l_pac / 4 + 1);
    {
        std::ifstream in(std::string(prefix) + ".pac", std::ios::binary);
        if (!in.read(reinterpret_cast<char *>(pac.data()), pac.size())) throw std::runtime_error("cannot read .pac");
    }
    const uint64_t nslots = uint64_t(1) << bits, mask = nslots - 1;
    std::vector<mi::Slot> slots(nslots, mi::Slot{0, mi::EMPTY, 0});
    uint64_t entries = 0, multi = 0;
    auto insert = [&](uint64_t key, uint32_t pos, bool forward, bool palindrome) {
        for (uint64_t h = mi::slot_of(key, bits);; h = (h + 1) & mask) {
            mi::Slot &s = slots[h];
            if (s.pos == mi::EMPTY) {
                if (++entries > nslots * 0.85) throw std::runtime_error("index too full; raise bits");
                s = mi::Slot{key, palindrome ? mi::MULTI : pos, forward};
                multi += palindrome;
                return;
            }
            if (s.key == key) {
                if (s.pos != pos && s.pos != mi::MULTI) { s.pos = mi::MULTI; ++multi; }
                return;
            }
        }
    };
    struct Item { uint64_t hash; int64_t pos; uint64_t key; bool forward, palindrome; };
    std::deque<Item> window;
    uint64_t fwd = 0, rev = 0;
    int64_t last_emitted = -1;
    const uint64_t kmask = ~uint64_t(0);
    for (int64_t i = 0; i < l_pac; ++i) {
        const uint64_t b = mi::pac_base(pac.data(), i);
        fwd = ((fwd << 2) | b) & kmask;
        rev = (rev >> 2) | ((3 - b) << 62);
        if (i < mi::K - 1) continue;
        const int64_t p = i - mi::K + 1;
        const uint64_t key = fwd < rev ? fwd : rev;
        const Item item{mi::mix(key), p, key, fwd <= rev, fwd == rev};
        while (!window.empty() && window.back().hash > item.hash) window.pop_back();
        window.push_back(item);
        while (window.front().pos <= p - mi::W) window.pop_front();
        if (p < mi::W - 1) continue;
        // Emit every k-mer of the window that attains its minimum.
        for (const Item &it : window) {
            if (it.hash != window.front().hash) break;
            if (it.pos > last_emitted) {
                insert(it.key, uint32_t(it.pos), it.forward, it.palindrome);
                last_emitted = it.pos;
            }
        }
    }
    mi::Header h{};
    memcpy(h.magic, "XTMINI1", 8);
    h.k = mi::K; h.w = mi::W; h.bits = bits; h.l_pac = l_pac; h.entries = entries;
    const std::string hash = mi::pac_hash(pac.data(), l_pac);
    memcpy(h.pac_hash, hash.c_str(), hash.size() + 1);
    const std::string partial = std::string(out) + ".partial";
    {
        std::ofstream f(partial, std::ios::binary);
        f.write(reinterpret_cast<const char *>(&h), sizeof h);
        f.write(reinterpret_cast<const char *>(slots.data()), slots.size() * sizeof(mi::Slot));
        if (!f) throw std::runtime_error("cannot write " + partial);
    }
    if (std::rename(partial.c_str(), out) != 0) throw std::runtime_error("cannot publish index");
    std::cout << "minimizers=" << entries << " multi=" << multi << " slots=" << nslots
              << " pac_hash=" << hash << '\n';
    return 0;
}

int main(int argc, char **argv)
{
    try {
        std::ios::sync_with_stdio(false);
        std::cin.tie(nullptr);
        const std::string_view mode(argv[1] ? argv[1] : "");
        if (mode == "minindex" && argc == 5) return minindex(argv[2], argv[3], number(argv[4]));
        if (mode == "certify" && argc == 7)
            return certify(argv[2], number(argv[3]), number(argv[4]), argv[5], argv[6]);
        if (mode == "certify-job" && argc == 5) return certify_job(argv[2], argv[3], argv[4]);
        if (mode == "verify-job" && argc == 3) return verify_job(argv[2]);
        if (mode == "plan" && argc == 7)
            return plan(argv[2], number(argv[3]), number(argv[4]), number(argv[5]), argv[6]);
        if (mode == "assemble" && argc >= 5) return assemble(argv[2], argv[3], {argv + 4, argv + argc});
        if (argc < 6)
            throw std::runtime_error("usage: exact_table {generate|build} CONTIG.fa LENGTH BEGIN END [RAW.bin]\n"
                                     "       exact_table certify RAW.bin BEGIN END CERT.log OUT.bin\n"
                                     "       exact_table minindex INDEX_PREFIX OUT.minindex BITS\n"
                                     "       exact_table plan INDEX_PREFIX LENGTH RANGE_BASES JOB_BASES WORKDIR\n"
                                     "       exact_table certify-job JOB.built CERT.log JOB.certified\n"
                                     "       exact_table verify-job JOB.certified\n"
                                     "       exact_table assemble INDEX_PREFIX OUT.table JOB.certified...");
        Contig contig(argv[2], number(argv[3]), number(argv[4]), number(argv[5]));
        if (mode == "generate" && argc == 6) {
            contig.generate();
            return 0;
        }
        if (mode == "build" && argc == 7) return build(contig, argv[6]);
        throw std::runtime_error("invalid mode or arguments");
    } catch (const std::exception &e) {
        std::cerr << "exact_table: " << e.what() << '\n';
        return 1;
    }
}
