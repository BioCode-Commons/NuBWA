#include "sra_reader.h"

#include <cstdio>
#include <cstring>
#include <exception>
#include <fstream>
#include <stdexcept>
#include <string>

namespace {

struct Fastq {
    explicit Fastq(const char *path) : input(path)
    {
        if (!input) throw std::runtime_error(std::string("cannot read ") + path);
    }

    void check(const bseq1_t &read, bool check_comment)
    {
        if (!std::getline(input, header) || !std::getline(input, bases) ||
            !std::getline(input, plus) || !std::getline(input, quality))
            throw std::runtime_error(std::string("truncated oracle at ") + read.name);
        const auto name_end = header.find_first_of(" \t");
        const size_t name_size = name_end == std::string::npos ? header.size() : name_end;
        if (header.empty() || header[0] != '@' ||
            header.compare(1, name_size - 1, read.name) != 0 ||
            (check_comment && (name_end == std::string::npos ||
                               header.compare(name_end + 1, std::string::npos, read.comment) != 0)) ||
            plus.empty() || plus[0] != '+' || bases != read.seq || quality != read.qual)
            throw std::runtime_error(std::string("record differs at ") + read.name + " (" + header + ")");
    }

    void finish()
    {
        if (std::getline(input, header) || !input.eof() || input.bad())
            throw std::runtime_error("extra records or I/O error in oracle");
    }

    std::ifstream input;
    std::string header, bases, plus, quality;
};

} // namespace

int main(int argc, char **argv)
{
    if ((argc != 3 && argc != 5 && argc != 6) ||
        std::strlen(argv[1]) != 1 || argv[1][0] < '1' || argv[1][0] > '3') {
        std::fputs("Usage: sra-decode THREADS RUN.sra [MATE1.fastq MATE2.fastq [ORPHANS.fastq]]\n", stderr);
        return 2;
    }

    try {
        const bool compare = argc >= 5;
        SraReader reader(argv[2], argv[1][0] - '0', compare);
        std::unique_ptr<Fastq> mate1, mate2, orphans_file;
        if (compare) {
            mate1 = std::make_unique<Fastq>(argv[3]);
            mate2 = std::make_unique<Fastq>(argv[4]);
        }
        if (argc == 6) orphans_file = std::make_unique<Fastq>(argv[5]);

        SraSpot spot;
        uint64_t pairs = 0, orphans = 0, bases = 0;
        while (reader.next(spot)) {
            if (spot.count == 2) {
                ++pairs;
                if (compare) {
                    mate1->check(spot.reads[0], true);
                    mate2->check(spot.reads[1], true);
                }
            } else if (spot.count == 1) {
                ++orphans;
                if (orphans_file) orphans_file->check(spot.reads[0], true);
                else if (compare) throw std::runtime_error("oracle for singleton reads is missing");
            }
            for (unsigned i = 0; i < spot.count; ++i)
                bases += spot.reads[i].l_seq;
        }
        if (compare) { mate1->finish(); mate2->finish(); }
        if (orphans_file) orphans_file->finish();
        std::printf("pairs=%llu orphans=%llu bases=%llu\n", (unsigned long long)pairs,
                    (unsigned long long)orphans, (unsigned long long)bases);
    } catch (const std::exception &e) {
        std::fprintf(stderr, "sra-decode: %s\n", e.what());
        return 1;
    }
}
