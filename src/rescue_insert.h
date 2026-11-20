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

#ifdef BWAOPT_RESCUE_INSERT_DIAGNOSTIC
struct rescue_insert_metrics {
    uint64_t regions = 0, cord = 0, visited = 0;
    size_t initial_n = 0;
    bool legacy_cached = false, legacy_survivor = false;
};
extern thread_local rescue_insert_metrics *rescue_insert_current;
#define RESCUE_INSERT_DIAG(code) do { if (rescue_insert_current) { code } } while (0)
#else
#define RESCUE_INSERT_DIAG(code) do {} while (0)
#endif

#endif
