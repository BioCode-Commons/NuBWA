#ifndef NUBWA_BAM_ENCODE_H
#define NUBWA_BAM_ENCODE_H

#include "bam_output.h"
#include "bwamem.h"
#include "kstring.h"

#include <cstring>
#include <vector>

struct BamReferenceIds {
    std::vector<int32_t> ids;
};

// The header and reference IDs follow the SAM header, including a supplied -H dictionary.
BamReferenceIds bam_write_header(BamOutput &out, const bntseq_t &bns, const char *extra_header);

// Begin a record in a per-read buffer and return its offset for bam_end_record.
size_t bam_begin_record(kstring_t *out, const BamReferenceIds &references,
                        const bseq1_t &read, const mem_aln_t &aln, const mem_aln_t *mate,
                        int64_t tlen, int qb, int qe, unsigned clip_op, int64_t reference_span);
void bam_end_record(kstring_t *out, size_t start, const mem_aln_t &aln,
                    unsigned clip_op, const char *name);
void bam_put_int(kstring_t *out, const char tag[2], int64_t value);
void bam_put_string(kstring_t *out, const char tag[2], const char *value);
void bam_put_float(kstring_t *out, const char tag[2], float value);
void bam_put_comment(kstring_t *out, const char *comment, const char *name, bool followed_by_tag);

// The host-endian size prefix is private to the pipeline and never written to BAM.
inline void bam_write_read(BamOutput &out, const char *buffer)
{
    size_t size;
    memcpy(&size, buffer, sizeof(size));
    out.write(buffer + sizeof(size), size);
}

#endif
