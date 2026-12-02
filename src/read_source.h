#pragma once

#include "bwa.h"

class ReadSource {
public:
    virtual ~ReadSource() = default;

    // Transfer both mates in input order. Each record stores its strings in
    // one allocation starting at name, as in the packed FASTQ path.
    virtual bool next_pair(bseq1_t (&reads)[2]) = 0;
};
