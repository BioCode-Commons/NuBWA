#ifndef BWAOPT_RESCUE_INSERT_H
#define BWAOPT_RESCUE_INSERT_H

#include "bwamem.h"

enum class rescue_insert_result {
    disabled, unproven, no_cache, unsupported, end_tie, redundant, rid_geometry,
    score_tie, survivor, count
};

bool mem_rescue_insert_enabled();

// The caller holds the current fixed-point certificate for this list and has
// no pending insertion. Every unsuccessful probe leaves the list/cache intact.
rescue_insert_result mem_rescue_insert(const mem_opt_t *opt, mem_alnreg_v *ma,
                                       const mem_alnreg_t &candidate);

#endif
