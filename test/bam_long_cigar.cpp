#include "bam_encode.h"
#include "bgzf_writer.h"
#include "profiling.h"

#include <cassert>
#include <cstdlib>
#include <string>
#include <vector>

uint64_t prof[LIM_R];
tprof_row tprof[LIM_R];

int main(int argc, char **argv)
{
    assert(argc == 4);
    FILE *sam = fopen(argv[1], "w");
    FILE *bam = fopen(argv[2], "wb");
    BgzfWriter output(bam, atoi(argv[3]), 2);
    bntann1_t chromosome{};
    char refname[] = "long-cigar-fixture";
    chromosome.name = refname;
    chromosome.len = 200000;
    bntseq_t bns{};
    bns.n_seqs = 1;
    bns.anns = &chromosome;
    bwa_print_sam_hdr(&bns, nullptr, sam);
    const auto ids = bam_write_header(output, bns, nullptr);
    mem_opt_t options{};
    for (const int ops : {65535, 65536, 70701}) {
        std::vector<uint32_t> cigar(ops + 1);
        std::string sequence, quality;
        for (int i = 0; i < ops; ++i) {
            cigar[i] = 16 | (i % 3);
            if (i % 3 != 2) {
                sequence.push_back(i % 5);
                quality.push_back('!' + (i % 94));
            }
        }
        memcpy(cigar.data() + ops, "0", 2);
        auto name = std::to_string(ops);
        bseq1_t read{};
        read.name = name.data();
        read.seq = sequence.data();
        read.qual = quality.data();
        read.l_seq = sequence.size();
        mem_aln_t aln{};
        aln.pos = 16380;
        aln.rid = 0;
        aln.n_cigar = ops;
        aln.cigar = cigar.data();
        aln.is_rev = ops == 65536;
        aln.flag = ops == 70701 ? 0x100 : 0;
        aln.score = 65536;
        aln.sub = 255;
        aln.alt_sc = 123; // Verify the rounded pa:f: value as well.

        kstring_t record{};
        options.bam_refs = nullptr;
        mem_aln2sam(&options, &bns, &record, &read, 1, &aln, 0, nullptr);
        fputs(record.s, sam);
        free(record.s);

        record = {};
        options.bam_refs = &ids;
        mem_aln2sam(&options, &bns, &record, &read, 1, &aln, 0, nullptr);
        bam_write_read(output, record.s);
        free(record.s);
    }
    output.finish();
    assert(fclose(sam) == 0 && fclose(bam) == 0);
}
