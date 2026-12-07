#pragma once

// The aligner's exact-read table builder mode: BWAOPT_EXACT_TABLE_BUILD=JOB
// (see exact_table_build.h for the job and output files). The reads file of a
// single-end `mem` run is the reference FASTA. The pipelined input runs a
// generator thread that emits the job's reads in place of a FASTQ parser
// (pipeio.cpp); the single-end SAM stage gives every read its table byte in
// place of SAM records (record_block, bwamem.cpp exact_table_byte); after the
// pipeline has ended, finish() writes every range's raw bytes and JOB.built,
// with the run's identifier, options fingerprint and reference hash, which do
// not depend on any read being aligned. The run also writes the certificate log
// (BWAOPT_EXACT_TABLE_CERT_LOG), which `exact_table certify-job` applies after
// the aligner has exited.
#include <atomic>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <random>
#include <string>
#include <vector>
#include "bntseq.h"
#include "bwa.h"
#include "exact_table_build.h"

namespace exact_table_build {

class Builder {
public:
    bool active() const { return active_; }

    // Reads the job, binds its ranges to the index contigs and to the FASTA
    // records, and allocates the raw bytes. Returns an error message, or an
    // empty string.
    std::string setup(const char *job_path, const char *fasta_path, const bntseq_t *bns)
    {
        try {
            job_path_ = job_path;
            const Job job = read_job(job_path_, JobFile::job);
            for (int i = 0; i < bns->n_seqs; ++i)
                if (bns->anns[i].is_alt) throw std::runtime_error("the index has ALT contigs");
            std::random_device random;
            char run[33];
            snprintf(run, sizeof run, "%08x%08x%08x%08x", random(), random(), random(), random());
            run_ = run;
            length_ = job.length;
            exact_cigar_ = std::to_string(length_) + "M";
            fasta_ = std::make_unique<Fasta>(fasta_path);
            int64_t previous_end = 0;
            std::vector<std::pair<const Fasta::Record *, uint64_t>> lengths;
            for (const Range &range : job.ranges) {
                auto part = std::make_unique<Part>();
                part->range = range;
                if (!plain_token(range.prefix)) throw std::runtime_error("invalid output prefix " + range.prefix);
                int rid = -1;
                for (int i = 0; i < bns->n_seqs; ++i)
                    if (range.contig == bns->anns[i].name) { rid = i; break; }
                if (rid < 0) throw std::runtime_error("contig " + range.contig + " is not in the index");
                const uint64_t contig_length = bns->anns[rid].len;
                if (range.end > contig_length)
                    throw std::runtime_error("range " + range.contig + ":" + std::to_string(range.begin) + "-" +
                                             std::to_string(range.end) + " ends after the contig");
                const Fasta::Record *record = fasta_->find(range.contig);
                if (!record) throw std::runtime_error("contig " + range.contig + " is not in the reads FASTA");
                uint64_t fasta_length = 0;
                for (const auto &known : lengths)
                    if (known.first == record) fasta_length = known.second;
                if (!fasta_length) lengths.emplace_back(record, fasta_length = fasta_->length(*record));
                if (fasta_length != contig_length)
                    throw std::runtime_error("contig " + range.contig + " has another length in the reads FASTA");
                part->record = record;
                part->range.offset = bns->anns[rid].offset;
                part->start = bns->anns[rid].offset + int64_t(range.begin);
                if (part->start < previous_end)
                    throw std::runtime_error("job ranges overlap or are not in index order");
                previous_end = part->start + int64_t(range.end - range.begin);
                part->bytes.assign(2 * (range.end - range.begin), absent);
                parts_.push_back(std::move(part));
            }
        } catch (const std::exception &e) {
            return e.what();
        }
        active_ = true;
        return "";
    }

    // Calls emit(name, name_size, seq, length) for every read of the job, in
    // job order: each window without an ambiguous base, forward then reverse.
    // Stops early when emit returns false; returns whether every read was
    // emitted.
    template <class Emit>
    bool generate(Emit &&emit)
    {
        // The contig and its reverse complement: the reverse read at pos is
        // reverse[n - pos - length, n - pos).
        std::string bases, reverse;
        const Fasta::Record *loaded = nullptr;
        char name[24];
        for (auto &part : parts_) {
            const Range &range = part->range;
            if (part->record != loaded) {
                bases = fasta_->bases(*part->record);
                reverse.resize(bases.size());
                for (size_t i = 0, n = bases.size(); i < n; ++i) reverse[i] = complement(bases[n - 1 - i]);
                loaded = part->record;
            }
            const std::vector<char> ok = valid_windows(bases, length_, range.begin, range.end);
            uint64_t reads = 0;
            for (uint64_t pos = range.begin; pos < range.end; ++pos) {
                if (!ok[pos - range.begin]) continue;
                for (int rev = 0; rev < 2; ++rev) {
                    const char *source = rev ? reverse.data() + (bases.size() - pos - length_) : bases.data() + pos;
                    const uint64_t id = 2 * (range.offset + pos) + rev;
                    const auto printed = std::to_chars(name, name + sizeof name, id);
                    if (!emit(name, size_t(printed.ptr - name), source, length_)) return false;
                    ++reads;
                }
            }
            part->range.reads = reads;
        }
        return true;
    }

    // SAM stage of a block of single-end reads: byte(i, id, read) gives read
    // i's table byte (bwamem.cpp exact_table_byte), from its regions instead
    // of SAM records.
    template <class Byte>
    void record_block(bseq1_t *seqs, int n, Byte &&byte)
    {
        Part *part = nullptr;
        uint64_t recorded = 0, eligible = 0;
        auto flush = [&] {
            if (!part) return;
            part->recorded.fetch_add(recorded, std::memory_order_relaxed);
            part->eligible.fetch_add(eligible, std::memory_order_relaxed);
            recorded = eligible = 0;
        };
        for (int i = 0; i < n; ++i) {
            try {
                const uint64_t id = number(seqs[i].name);
                const int64_t g = int64_t(id >> 1);
                if (!part || g < part->start || g >= part->start + int64_t(part->range.end - part->range.begin)) {
                    flush();
                    part = find(g);
                }
                const uint64_t pos = uint64_t(g - part->range.offset);
                const TableRead read{part->range.contig, pos, bool(id & 1), length_, exact_cigar_};
                const uint8_t value = byte(i, id, read);
                part->bytes[2 * (pos - part->range.begin) + (id & 1)] = value;
                ++recorded;
                eligible += value != absent;
            } catch (const std::exception &e) {
                fprintf(stderr, "[exact-table] builder: read %s: %s\n", seqs[i].name, e.what());
                exit(EXIT_FAILURE);
            }
        }
        flush();
    }

    const std::string &run() const { return run_; }

    // After the pipeline: every generated read must have been recorded once.
    // Writes PREFIX.raw for every range, then JOB.built with the run's options
    // fingerprint and reference hash.
    bool finish(const std::string &options, const std::string &pac_hash)
    {
        try {
            Job built;
            built.length = length_;
            built.run = run_;
            built.options = options;
            built.pac_hash = pac_hash;
            for (auto &part : parts_) {
                Range &range = part->range;
                if (part->recorded.load() != range.reads)
                    throw std::runtime_error("range " + range.prefix + ": " + std::to_string(range.reads) +
                                             " reads generated, " + std::to_string(part->recorded.load()) +
                                             " recorded");
                range.eligible = part->eligible.load();
                range.raw_hash = content_hash(part->bytes.data(), part->bytes.size());
                publish(part->bytes.data(), part->bytes.size(), range.prefix + ".raw");
                fprintf(stderr, "[exact-table] built contig=%s begin=%llu end=%llu entries=%zu aligned=%llu "
                        "eligible_uncertified=%llu\n", range.contig.c_str(), (unsigned long long)range.begin,
                        (unsigned long long)range.end, part->bytes.size(), (unsigned long long)range.reads,
                        (unsigned long long)range.eligible);
                built.ranges.push_back(range);
                std::vector<uint8_t>().swap(part->bytes);
            }
            publish_text(job_text(built, JobFile::built), job_path_ + ".built");
        } catch (const std::exception &e) {
            fprintf(stderr, "[exact-table] builder: %s\n", e.what());
            return false;
        }
        return true;
    }

private:
    struct Part {
        Range range;
        int64_t start = 0;   // index position of range.begin
        const Fasta::Record *record = nullptr;
        std::vector<uint8_t> bytes;
        std::atomic<uint64_t> recorded{0}, eligible{0};
    };

    Part *find(int64_t g)
    {
        auto it = std::upper_bound(parts_.begin(), parts_.end(), g,
                                   [](int64_t x, const std::unique_ptr<Part> &p) { return x < p->start; });
        if (it == parts_.begin()) throw std::runtime_error("read outside the job's ranges");
        Part *p = (--it)->get();
        if (g >= p->start + int64_t(p->range.end - p->range.begin))
            throw std::runtime_error("read outside the job's ranges");
        return p;
    }

    bool active_ = false;
    size_t length_ = 0;
    std::string job_path_, exact_cigar_, run_;
    std::unique_ptr<Fasta> fasta_;
    std::vector<std::unique_ptr<Part>> parts_;
};

inline Builder &builder()
{
    static Builder b;
    return b;
}

}  // namespace exact_table_build
