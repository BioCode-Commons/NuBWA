/*************************************************************************************
                           The MIT License

   BWA-MEM2  (Sequence alignment using Burrows-Wheeler Transform),
   Copyright (C) 2019  Intel Corporation, Heng Li.

   Permission is hereby granted, free of charge, to any person obtaining
   a copy of this software and associated documentation files (the
   "Software"), to deal in the Software without restriction, including
   without limitation the rights to use, copy, modify, merge, publish,
   distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to
   the following conditions:

   The above copyright notice and this permission notice shall be
   included in all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
   SOFTWARE.

Authors: Sanchit Misra <sanchit.misra@intel.com>; Vasimuddin Md <vasimuddin.md@intel.com>;
*****************************************************************************************/

#ifndef _FMI_SEARCH_H
#define _FMI_SEARCH_H

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <immintrin.h>
#include <limits.h>
#include <fstream>
#if defined(BWAOPT_TEXT_SA_INDEX) || defined(BWAOPT_FULL_SA_INDEX)
#include <memory>
#endif
#ifdef BWAOPT_FULL_SA_INDEX
namespace paired_fm { class FullIndex; }
#endif
#if defined(BWAOPT_TEXT_SA_REPLAY) || defined(BWAOPT_TEXT_SA_INDEX)
namespace paired_fm {
class TextSamples;
struct LegacyView;
}
#endif

#include "read_index_ele.h"
#include "bwa.h"

#define DUMMY_CHAR 6

#define assert_not_null(x, size, cur_alloc) \
        if (x == NULL) { fprintf(stderr, "Allocation of %0.2lf GB for " #x " failed.\nCurrent Allocation = %0.2lf GB\n", size * 1.0 /(1024*1024*1024), cur_alloc * 1.0 /(1024*1024*1024)); exit(EXIT_FAILURE); }

#define CP_BLOCK_SIZE 64
#define CP_FILENAME_SUFFIX ".bwt.2bit.64"
#define CP_MASK 63
#define CP_SHIFT 6

typedef struct checkpoint_occ_scalar
{
    int64_t cp_count[4];
    uint64_t one_hot_bwt_str[4];
}CP_OCC;

#if defined(__clang__) || defined(__GNUC__)
static inline int _mm_countbits_64(unsigned long x) {
    return __builtin_popcountl(x);
}
#endif

#define \
GET_OCC(pp, c, occ_id_pp, y_pp, occ_pp, one_hot_bwt_str_c_pp, match_mask_pp) \
                int64_t occ_id_pp = pp >> CP_SHIFT; \
                int64_t y_pp = pp & CP_MASK; \
                int64_t occ_pp = cp_occ[occ_id_pp].cp_count[c]; \
                uint64_t one_hot_bwt_str_c_pp = cp_occ[occ_id_pp].one_hot_bwt_str[c]; \
                uint64_t match_mask_pp = one_hot_bwt_str_c_pp & one_hot_mask_array[y_pp]; \
                occ_pp += _mm_countbits_64(match_mask_pp);

typedef struct smem_struct
{
#ifdef BWAOPT_SMEM_DEBUG_LAYOUT
    uint64_t info; // for debug
#endif
    uint32_t rid;
    uint32_t m, n;
    int64_t k, l, s;
}SMEM;

#ifdef BWAOPT_REPEAT_PREFIX
namespace repeat_prefix {
class Annotation;
enum class LocateResult : uint8_t { Pending, Found, Invalid };
struct TruePositionWalk {
    enum class Stage : uint8_t { Start, Walk, Rank, Sample };
    uint64_t row, distance;
    unsigned remaining;
    Stage stage;
};
}
#endif

#define SAL_PFD 16


class FMI_search: public indexEle
{
    public:
    FMI_search(const char *fname);
    ~FMI_search();
    void release_checkpoints(bool during_aln);
    //int64_t beCalls;
    
    int build_index();
    void load_index(int nthreads = 1);
#ifdef BWAOPT_PASS3_TABLE
    void build_pass3_table(int nthreads, int min_seed_len);
#endif

    void getSMEMs(uint8_t *enc_qdb,
                  int32_t numReads,
                  int32_t batch_size,
                  int32_t readlength,
                  int32_t minSeedLengh,
                  int32_t numthreads,
                  SMEM *matchArray,
                  int64_t *numTotalSmem);
    
    void getSMEMsOnePosOneThread(uint8_t *enc_qdb,
                                 int32_t *query_pos_array,
                                 int32_t *min_intv_array,
                                 int32_t *rid_array,
                                 int32_t numReads,
                                 int32_t batch_size,
                                 const bseq1_t *seq_,
                                 int32_t *query_cum_len_ar,
                                 int32_t  max_readlength,
                                 int32_t minSeedLen,
                                 SMEM *matchArray,
                                 int64_t *__numTotalSmem);
    
    void getSMEMsAllPosOneThread(uint8_t *enc_qdb,
                                 int32_t *min_intv_array,
                                 int32_t *rid_array,
                                 int32_t numReads,
                                 int32_t batch_size,
                                 const bseq1_t *seq_,
                                 int32_t *query_cum_len_ar,
                                 int32_t max_readlength,
                                 int32_t minSeedLen,
                                 SMEM *matchArray,
                                 int64_t *__numTotalSmem);
        
    
    int64_t bwtSeedStrategyAllPosOneThread(uint8_t *enc_qdb,
                                           int32_t *max_intv_array,
                                           int32_t numReads,
                                           const bseq1_t *seq_,
                                           int32_t *query_cum_len_ar,
                                           int32_t minSeedLen,
                                           SMEM *matchArray);
        
    // Latency-tolerant (interleaved) versions of the three SMEM passes.
    // Each thread advances up to smem_batch_k() independent reads/items in
    // round-robin, prefetching the next cp_occ lines of one item before
    // switching to the next.  The produced SMEM arrays are identical, in
    // content and order, to the corresponding stock functions above.
    void getSMEMsAllPosBatched(const uint8_t *enc_qdb,
                               int32_t numReads,
                               const bseq1_t *seq_,
                               const int32_t *query_cum_len_ar,
                               int32_t max_readlength,
                               int32_t minSeedLen,
                               SMEM *matchArray,
                               int64_t *__numTotalSmem);

    void getSMEMsOnePosBatched(const uint8_t *enc_qdb,
                               int32_t *query_pos_array,
                               const int32_t *min_intv_array,
                               const int32_t *rid_array,
                               int32_t numItems,
                               const bseq1_t *seq_,
                               const int32_t *query_cum_len_ar,
                               int32_t max_readlength,
                               int32_t minSeedLen,
                               SMEM *matchArray,
                               int64_t *__numTotalSmem);

    int64_t bwtSeedStrategyBatched(const uint8_t *enc_qdb,
                                   const int32_t *max_intv_array,
                                   int32_t numReads,
                                   const bseq1_t *seq_,
                                   const int32_t *query_cum_len_ar,
                                   int32_t minSeedLen,
                                   SMEM *matchArray);

    static int smem_batch_k();
    static int smem_simd();
    static int smem_simd_built();
#ifdef BWAOPT_EXPERIMENTAL
    static void smem_set_variant(int v);
#endif
#ifdef BWAOPT_REPEAT_PREFIX
    bool repeat_reseed_enabled() const { return repeat_annotation != nullptr; }
    void getSMEMsOnePosRepeat(const uint8_t *enc_qdb, int32_t *query_pos_array,
                              const int32_t *min_intv_array, const int32_t *rid_array,
                              int32_t numItems, const bseq1_t *seq_,
                              const int32_t *query_cum_len_ar, int32_t max_readlength,
                              int32_t minSeedLen, SMEM *matchArray, int64_t *numOut,
                              const SMEM *parents, const int64_t *parent_indices);
#ifdef BWAOPT_REPEAT_VERIFY_LOCATE
    bool repeat_witness_position(uint64_t row, uint64_t &position) const;
#endif
#endif
    // Sort the SMEMs of one block into the order produced by the stock
    // qsort(compare_smem) + per-read ks_introsort(intv_lt1).  Returns false
    // (array untouched) if the stock sort has to be used instead.
    static bool sortSMEMsFast(SMEM *matchArray, int64_t numSmem, int32_t numReads);

    void sortSMEMs(SMEM *matchArray,
                   int64_t numTotalSmem[],
                   int32_t numReads,
                   int32_t readlength,
                   int nthreads);
    int64_t get_sa_entry(int64_t pos);
    void get_sa_entries(int64_t *posArray,
                        int64_t *coordArray,
                        uint32_t count,
                        int32_t nthreads);
    void get_sa_entries(SMEM *smemArray,
                        int64_t *coordArray,
                        int32_t *coordCountArray,
                        uint32_t count,
                        int32_t max_occ);
    int64_t get_sa_entry_compressed(int64_t pos, int tid=0);
    void get_sa_entries(SMEM *smemArray,
                        int64_t *coordArray,
                        int32_t *coordCountArray,
                        uint32_t count,
                        int32_t max_occ,
                        int tid);
    int64_t call_one_step(int64_t pos, int64_t &sa_entry, int64_t &offset);
    void get_sa_entries_prefetch(SMEM *smemArray, int64_t *coordArray,
                                 int64_t *coordCountArray, int64_t count,
                                 const int32_t max_occ, int tid, int64_t &id_);
    
    int64_t reference_seq_len;
    int64_t sentinel_index;
private:
        char file_name[PATH_MAX];
        int64_t index_alloc;
        int64_t count[5];
        uint32_t *sa_ls_word;
        int8_t *sa_ms_byte;
        CP_OCC *cp_occ;

#ifdef BWAOPT_FULL_SA_INDEX
        std::unique_ptr<paired_fm::FullIndex> full_index_;
        void try_load_full_index(FILE *legacy_file);
#endif
        void prefetch_rank(int64_t row) const;

        uint64_t *one_hot_mask_array;
#ifdef BWAOPT_REPEAT_PREFIX
        class RepeatLocator;
        repeat_prefix::Annotation *repeat_annotation = nullptr;
#endif

#if defined(BWAOPT_TEXT_SA_REPLAY) || defined(BWAOPT_TEXT_SA_INDEX)
        paired_fm::LegacyView text_sa_view() const;
#endif
#ifdef BWAOPT_TEXT_SA_INDEX
        std::unique_ptr<paired_fm::TextSamples> text_samples_;
        void try_load_text_sa(FILE *legacy_file);
#endif

        int64_t pac_seq_len(const char *fn_pac);
        void pac2nt(const char *fn_pac,
                    std::string &reference_seq);
        int build_fm_index(const char *ref_file_name,
                               char *binary_seq,
                               int64_t ref_seq_len,
                               int64_t *sa_bwt,
                               int64_t *count);
        SMEM backwardExt(SMEM smem, uint8_t a);
#ifdef BWAOPT_PASS3_TABLE
        struct Pass3Entry {
            uint64_t start_low_width, opposite_high_width;
        };
        static constexpr uint64_t pass3_mask = (1ULL << 40) - 1;
        Pass3Entry *pass3_table = nullptr;
        int pass3_k = 0;
#endif
        template<int KIND, int SIMD, int TABLE_K = 0, bool REPEAT = false> void smemBatchedDriver(const uint8_t *enc_qdb,
                                                  int32_t *query_pos_array,
                                                  const int32_t *intv_array,
                                                  const int32_t *rid_array,
                                                  int32_t numItems,
                                                  const bseq1_t *seq_,
                                                  const int32_t *query_cum_len_ar,
                                                  int32_t max_readlength,
                                                  int32_t minSeedLen,
                                                  SMEM *matchArray,
                                                  int64_t *numOut,
                                                  const SMEM *parents = nullptr,
                                                  const int64_t *parent_indices = nullptr);
};

#endif
