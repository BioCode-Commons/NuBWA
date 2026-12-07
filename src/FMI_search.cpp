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

#include <stdio.h>
#include <memory>
#include "sais.h"
#include "FMI_search.h"
#include "cross_witness.h"
#include "cross_witness_binding.h"
#include "teardown_overlap.h"
#include "memcpy_bwamem.h"
#include "profiling.h"
#include "index_memory.h"
#include "fm_core.h"
#include "sa_row_cache.h"
#include "full_sa_queue.h"
#include "packed_locate.h"
#include "paired_fm_index.h"
#include <chrono>
#include <stdexcept>
#include <unistd.h>
#include <new>
#include "repeat_prefix.h"
#include "expanded_reference_map.h"

#ifdef __cplusplus
extern "C" {
#endif
#include "safe_str_lib.h"
#ifdef __cplusplus
}
#endif

FMI_search::FMI_search(const char *fname)
{
    fprintf(stderr, "* Entering FMI_search\n");
    //strcpy(file_name, fname);
    strcpy_s(file_name, PATH_MAX, fname);
    reference_seq_len = 0;
    sentinel_index = 0;
    index_alloc = 0;
    sa_ls_word = NULL;
    sa_ms_byte = NULL;
    cp_occ = NULL;
    one_hot_mask_array = NULL;
}

FMI_search::~FMI_search()
{
    index_thp::release(pass3_table);
    delete repeat_annotation;
    if(sa_ms_byte)
        _mm_free(sa_ms_byte);
    if(sa_ls_word)
        _mm_free(sa_ls_word);
    release_checkpoints(false);
    if(one_hot_mask_array)
        _mm_free(one_hot_mask_array);
}

bool exact_table_keeps_index();   // bwamem.cpp

void FMI_search::release_checkpoints(bool during_aln)
{
    // The exact-read table path may seed reads again in the alignment and
    // SAM stages of the final batch, so the index stays until teardown while
    // a table may be in use.
    if (during_aln && exact_table_keeps_index()) return;
    if (packed_locate::is_packed(text_samples_.get())) {
        std::fprintf(stderr, "[leader-packed-sa] release_phase=%s\n", during_aln ? "aln" : "normal");
        text_samples_.reset();
    }
    if (!cp_occ) return;
    CP_OCC *checkpoints = cp_occ;
    cp_occ = nullptr;
    teardown::release(checkpoints);
}

int64_t FMI_search::pac_seq_len(const char *fn_pac)
{
	FILE *fp;
	int64_t pac_len;
	uint8_t c;
	fp = xopen(fn_pac, "rb");
	err_fseek(fp, -1, SEEK_END);
	pac_len = err_ftell(fp);
	err_fread_noeof(&c, 1, 1, fp);
	err_fclose(fp);
	return (pac_len - 1) * 4 + (int)c;
}

void FMI_search::pac2nt(const char *fn_pac, std::string &reference_seq)
{
	uint8_t *buf2;
	int64_t i, pac_size, seq_len;
	FILE *fp;

	// initialization
	seq_len = pac_seq_len(fn_pac);
    assert(seq_len > 0);
    assert(seq_len <= 0x7fffffffffL);
	fp = xopen(fn_pac, "rb");

	// prepare sequence
	pac_size = (seq_len>>2) + ((seq_len&3) == 0? 0 : 1);
	buf2 = (uint8_t*)calloc(pac_size, 1);
    assert(buf2 != NULL);
	err_fread_noeof(buf2, 1, pac_size, fp);
	err_fclose(fp);
	for (i = 0; i < seq_len; ++i) {
		int nt = buf2[i>>2] >> ((3 - (i&3)) << 1) & 3;
        switch(nt)
        {
            case 0:
                reference_seq += "A";
            break;
            case 1:
                reference_seq += "C";
            break;
            case 2:
                reference_seq += "G";
            break;
            case 3:
                reference_seq += "T";
            break;
            default:
                fprintf(stderr, "ERROR! Value of nt is not in 0,1,2,3!");
                exit(EXIT_FAILURE);
        }
	}
    for(i = seq_len - 1; i >= 0; i--)
    {
        char c = reference_seq[i];
        switch(c)
        {
            case 'A':
                reference_seq += "T";
            break;
            case 'C':
                reference_seq += "G";
            break;
            case 'G':
                reference_seq += "C";
            break;
            case 'T':
                reference_seq += "A";
            break;
        }
    }
	free(buf2);
}

int FMI_search::build_fm_index(const char *ref_file_name, char *binary_seq, int64_t ref_seq_len, int64_t *sa_bwt, int64_t *count) {
    printf("ref_seq_len = %ld\n", ref_seq_len);
    fflush(stdout);

    char outname[PATH_MAX];

    strcpy_s(outname, PATH_MAX, ref_file_name);
    strcat_s(outname, PATH_MAX, CP_FILENAME_SUFFIX);
    //sprintf(outname, "%s.bwt.2bit.%d", ref_file_name, CP_BLOCK_SIZE);

    std::fstream outstream (outname, std::ios::out | std::ios::binary);
    outstream.seekg(0);	

    printf("count = %ld, %ld, %ld, %ld, %ld\n", count[0], count[1], count[2], count[3], count[4]);
    fflush(stdout);

    uint8_t *bwt;

    ref_seq_len++;
    outstream.write((char *)(&ref_seq_len), 1 * sizeof(int64_t));
    outstream.write((char*)count, 5 * sizeof(int64_t));

    int64_t i;
    int64_t ref_seq_len_aligned = ((ref_seq_len + CP_BLOCK_SIZE - 1) / CP_BLOCK_SIZE) * CP_BLOCK_SIZE;
    int64_t size = ref_seq_len_aligned * sizeof(uint8_t);
    bwt = (uint8_t *)_mm_malloc(size, 64);
    assert_not_null(bwt, size, index_alloc);

    int64_t sentinel_index = -1;
    for(i=0; i< ref_seq_len; i++)
    {
        if(sa_bwt[i] == 0)
        {
            bwt[i] = 4;
            printf("BWT[%ld] = 4\n", i);
            sentinel_index = i;
        }
        else
        {
            char c = binary_seq[sa_bwt[i]-1];
            switch(c)
            {
                case 0: bwt[i] = 0;
                          break;
                case 1: bwt[i] = 1;
                          break;
                case 2: bwt[i] = 2;
                          break;
                case 3: bwt[i] = 3;
                          break;
                default:
                        fprintf(stderr, "ERROR! i = %ld, c = %c\n", i, c);
                        exit(EXIT_FAILURE);
            }
        }
    }
    for(i = ref_seq_len; i < ref_seq_len_aligned; i++)
        bwt[i] = DUMMY_CHAR;


    printf("CP_SHIFT = %d, CP_MASK = %d\n", CP_SHIFT, CP_MASK);
    printf("sizeof CP_OCC = %ld\n", sizeof(CP_OCC));
    fflush(stdout);
    // create checkpointed occ
    int64_t cp_occ_size = (ref_seq_len >> CP_SHIFT) + 1;
    CP_OCC *cp_occ = NULL;

    size = cp_occ_size * sizeof(CP_OCC);
    cp_occ = (CP_OCC *)_mm_malloc(size, 64);
    assert_not_null(cp_occ, size, index_alloc);
    memset(cp_occ, 0, cp_occ_size * sizeof(CP_OCC));
    int64_t cp_count[16];

    memset(cp_count, 0, 16 * sizeof(int64_t));
    for(i = 0; i < ref_seq_len; i++)
    {
        if((i & CP_MASK) == 0)
        {
            CP_OCC cpo;
            cpo.cp_count[0] = cp_count[0];
            cpo.cp_count[1] = cp_count[1];
            cpo.cp_count[2] = cp_count[2];
            cpo.cp_count[3] = cp_count[3];

			int32_t j;
            cpo.one_hot_bwt_str[0] = 0;
            cpo.one_hot_bwt_str[1] = 0;
            cpo.one_hot_bwt_str[2] = 0;
            cpo.one_hot_bwt_str[3] = 0;

			for(j = 0; j < CP_BLOCK_SIZE; j++)
			{
                cpo.one_hot_bwt_str[0] = cpo.one_hot_bwt_str[0] << 1;
                cpo.one_hot_bwt_str[1] = cpo.one_hot_bwt_str[1] << 1;
                cpo.one_hot_bwt_str[2] = cpo.one_hot_bwt_str[2] << 1;
                cpo.one_hot_bwt_str[3] = cpo.one_hot_bwt_str[3] << 1;
				uint8_t c = bwt[i + j];
                //printf("c = %d\n", c);
                if(c < 4)
                {
                    cpo.one_hot_bwt_str[c] += 1;
                }
			}

            cp_occ[i >> CP_SHIFT] = cpo;
        }
        cp_count[bwt[i]]++;
    }
    outstream.write((char*)cp_occ, cp_occ_size * sizeof(CP_OCC));
    _mm_free(cp_occ);
    _mm_free(bwt);

    #if SA_COMPRESSION  

    size = ((ref_seq_len >> SA_COMPX)+ 1)  * sizeof(uint32_t);
    uint32_t *sa_ls_word = (uint32_t *)_mm_malloc(size, 64);
    assert_not_null(sa_ls_word, size, index_alloc);
    size = ((ref_seq_len >> SA_COMPX) + 1) * sizeof(int8_t);
    int8_t *sa_ms_byte = (int8_t *)_mm_malloc(size, 64);
    assert_not_null(sa_ms_byte, size, index_alloc);
    int64_t pos = 0;
    for(i = 0; i < ref_seq_len; i++)
    {
        if ((i & SA_COMPX_MASK) == 0)
        {
            sa_ls_word[pos] = sa_bwt[i] & 0xffffffff;
            sa_ms_byte[pos] = (sa_bwt[i] >> 32) & 0xff;
            pos++;
        }
    }
    fprintf(stderr, "pos: %d, ref_seq_len__: %ld\n", pos, ref_seq_len >> SA_COMPX);
    outstream.write((char*)sa_ms_byte, ((ref_seq_len >> SA_COMPX) + 1) * sizeof(int8_t));
    outstream.write((char*)sa_ls_word, ((ref_seq_len >> SA_COMPX) + 1) * sizeof(uint32_t));
    
    #else
    
    size = ref_seq_len * sizeof(uint32_t);
    uint32_t *sa_ls_word = (uint32_t *)_mm_malloc(size, 64);
    assert_not_null(sa_ls_word, size, index_alloc);
    size = ref_seq_len * sizeof(int8_t);
    int8_t *sa_ms_byte = (int8_t *)_mm_malloc(size, 64);
    assert_not_null(sa_ms_byte, size, index_alloc);
    for(i = 0; i < ref_seq_len; i++)
    {
        sa_ls_word[i] = sa_bwt[i] & 0xffffffff;
        sa_ms_byte[i] = (sa_bwt[i] >> 32) & 0xff;
    }
    outstream.write((char*)sa_ms_byte, ref_seq_len * sizeof(int8_t));
    outstream.write((char*)sa_ls_word, ref_seq_len * sizeof(uint32_t));
    
    #endif

    outstream.write((char *)(&sentinel_index), 1 * sizeof(int64_t));
    outstream.close();
    printf("max_occ_ind = %ld\n", i >> CP_SHIFT);    
    fflush(stdout);

    _mm_free(sa_ms_byte);
    _mm_free(sa_ls_word);
    return 0;
}

int FMI_search::build_index() {

    char *prefix = file_name;
    uint64_t startTick;
    startTick = __rdtsc();
    index_alloc = 0;

    std::string reference_seq;
    char pac_file_name[PATH_MAX];
    strcpy_s(pac_file_name, PATH_MAX, prefix);
    strcat_s(pac_file_name, PATH_MAX, ".pac");
    //sprintf(pac_file_name, "%s.pac", prefix);
    pac2nt(pac_file_name, reference_seq);
	int64_t pac_len = reference_seq.length();
    int status;
    int64_t size = pac_len * sizeof(char);
    char *binary_ref_seq = (char *)_mm_malloc(size, 64);
    index_alloc += size;
    assert_not_null(binary_ref_seq, size, index_alloc);
    char binary_ref_name[PATH_MAX];
    strcpy_s(binary_ref_name, PATH_MAX, prefix);
    strcat_s(binary_ref_name, PATH_MAX, ".0123");
    //sprintf(binary_ref_name, "%s.0123", prefix);
    std::fstream binary_ref_stream (binary_ref_name, std::ios::out | std::ios::binary);
    binary_ref_stream.seekg(0);
    fprintf(stderr, "init ticks = %llu\n", __rdtsc() - startTick);
    startTick = __rdtsc();
    int64_t i, count[16];
	memset(count, 0, sizeof(int64_t) * 16);
    for(i = 0; i < pac_len; i++)
    {
        switch(reference_seq[i])
        {
            case 'A':
            binary_ref_seq[i] = 0, ++count[0];
            break;
            case 'C':
            binary_ref_seq[i] = 1, ++count[1];
            break;
            case 'G':
            binary_ref_seq[i] = 2, ++count[2];
            break;
            case 'T':
            binary_ref_seq[i] = 3, ++count[3];
            break;
            default:
            binary_ref_seq[i] = 4;

        }
    }
    count[4]=count[0]+count[1]+count[2]+count[3];
    count[3]=count[0]+count[1]+count[2];
    count[2]=count[0]+count[1];
    count[1]=count[0];
    count[0]=0;
    fprintf(stderr, "ref seq len = %ld\n", pac_len);
    binary_ref_stream.write(binary_ref_seq, pac_len * sizeof(char));
    fprintf(stderr, "binary seq ticks = %llu\n", __rdtsc() - startTick);
    startTick = __rdtsc();

    size = (pac_len + 2) * sizeof(int64_t);
    int64_t *suffix_array=(int64_t *)_mm_malloc(size, 64);
    index_alloc += size;
    assert_not_null(suffix_array, size, index_alloc);
    startTick = __rdtsc();
	//status = saisxx<const char *, int64_t *, int64_t>(reference_seq.c_str(), suffix_array + 1, pac_len, 4);
	status = saisxx(reference_seq.c_str(), suffix_array + 1, pac_len);
	suffix_array[0] = pac_len;
    fprintf(stderr, "build suffix-array ticks = %llu\n", __rdtsc() - startTick);
    startTick = __rdtsc();

	build_fm_index(prefix, binary_ref_seq, pac_len, suffix_array, count);
    fprintf(stderr, "build fm-index ticks = %llu\n", __rdtsc() - startTick);
    _mm_free(binary_ref_seq);
    _mm_free(suffix_array);
    return 0;
}

paired_fm::LegacyView FMI_search::text_sa_view() const
{
    paired_fm::LegacyView legacy{};
    legacy.rows = reference_seq_len;
    legacy.sentinel = sentinel_index;
    std::copy_n(count, legacy.first.size(), legacy.first.begin());
    legacy.occ = cp_occ;
    return legacy;
}

void FMI_search::try_load_text_sa(FILE *legacy_file, int nthreads)
{
    const char *path = getenv("BWAOPT_TEXT_SA");
    if (!path || !*path)
        return;
    using Clock = std::chrono::steady_clock;
    const auto started = Clock::now();
    try {
        const std::string prefix(file_name);
        const auto stamps = paired_fm::reference_stamps(file_name);
        if (paired_fm::reference_file_stamp(fileno(legacy_file)) != stamps[0])
            throw std::runtime_error("reference BWT changed while loading");
        const auto stamp_done = Clock::now();

        const auto samples_begin = ftello(legacy_file);
        if (samples_begin < 0 || fseeko(legacy_file, -static_cast<off_t>(sizeof(int64_t)), SEEK_END) != 0)
            throw std::runtime_error("cannot seek to legacy sentinel");
        int64_t sentinel;
        const bool read_sentinel = fread(&sentinel, sizeof(sentinel), 1, legacy_file) == 1;
        if (fseeko(legacy_file, samples_begin, SEEK_SET) != 0)
            throw std::runtime_error("cannot restore legacy sample offset");
        if (!read_sentinel || sentinel < 0 || sentinel >= reference_seq_len)
            throw std::runtime_error("invalid legacy sentinel");

        paired_fm::TextSampleLoadTimes times;
        const auto io = paired_fm::text_sample_io_from_env();
        auto candidate = std::make_unique<paired_fm::TextSamples>(paired_fm::TextSamples::read_sidecar(
            path, stamps, reference_seq_len, sentinel, times, nullptr, io, &prefix, nthreads));
        auto legacy = text_sa_view();
        legacy.sentinel = sentinel;
        const int descriptor = fileno(legacy_file);
        const off_t sample_slots = (reference_seq_len >> SA_COMPX) + 1;
        const off_t last_slot = (reference_seq_len - 1) >> SA_COMPX;
        const auto verify_sample = [&](off_t slot) {
            uint8_t high;
            uint32_t low;
            if (pread(descriptor, &high, sizeof(high), samples_begin + slot) != sizeof(high) ||
                pread(descriptor, &low, sizeof(low), samples_begin + sample_slots + slot * sizeof(low)) != sizeof(low) ||
                candidate->true_position(legacy, static_cast<paired_fm::Row>(slot) << SA_COMPX) !=
                    ((paired_fm::Row{high} << 32) | low))
                throw std::runtime_error("text samples disagree with legacy anchor");
        };
        if (candidate->true_position(legacy, sentinel) != 0 || (reference_seq_len > 1 &&
            candidate->true_position(legacy, candidate->predecessor_of_sentinel()) != 1))
            throw std::runtime_error("text samples disagree with legacy sentinel");
        for (off_t i = 0; i <= last_slot; i += std::max<off_t>(1, last_slot / 16))
            verify_sample(i);
        verify_sample(last_slot);
        if (paired_fm::reference_stamps(file_name) != stamps ||
            paired_fm::reference_file_stamp(fileno(legacy_file)) != stamps[0])
            throw std::runtime_error("reference changed while validating text samples");

        sentinel_index = sentinel;
        text_samples_ = std::move(candidate);
        using Verification = paired_fm::TextSampleLoadTimes::Verification;
        const char *verification = "serial";
        if (times.verification == Verification::Parallel)
            verification = "parallel";
        else if (times.verification == Verification::ParallelFallback)
            verification = "parallel-fallback";
        fprintf(stderr, "[text-sa] rows=%ld bytes=%zu stride=%u io=%s workers=%u "
                        "stamp_s=%.6f map_s=%.6f touch_s=%.6f payload_s=%.6f "
                        "crc_s=%.6f validate_s=%.6f total_s=%.6f verify=%s joint_s=%.6f\n",
                reference_seq_len, text_samples_->locate_bytes(), text_samples_->stride(),
                paired_fm::text_sample_io_name(io.mode), io.workers,
                std::chrono::duration<double>(stamp_done - started).count(),
                times.mapping_seconds, times.first_touch_seconds, times.payload_seconds,
                times.checksum_seconds, times.validation_seconds,
                std::chrono::duration<double>(Clock::now() - started).count(),
                verification, times.parallel_verify_seconds);
    } catch (const std::exception &error) {
        fprintf(stderr, "[text-sa] using legacy samples (%s)\n", error.what());
    }
}

static_assert(sizeof(CP_OCC) == fm_core::checkpoint_bytes && CP_SHIFT == fm_core::checkpoint_shift,
              "fm-core checkpoint geometry");

void FMI_search::load_index(int nthreads)
{
    one_hot_mask_array = (uint64_t *)_mm_malloc(64 * sizeof(uint64_t), 64);
    one_hot_mask_array[0] = 0;
    uint64_t base = 0x8000000000000000L;
    one_hot_mask_array[1] = base;
    int64_t i = 0;
    for(i = 2; i < 64; i++)
    {
        one_hot_mask_array[i] = (one_hot_mask_array[i - 1] >> 1) | base;
    }

    char *ref_file_name = file_name;
    //beCalls = 0;
    char cp_file_name[PATH_MAX];
    strcpy_s(cp_file_name, PATH_MAX, ref_file_name);
    strcat_s(cp_file_name, PATH_MAX, CP_FILENAME_SUFFIX);

    // Read the BWT and FM index of the reference sequence
    FILE *cpstream = NULL;
    cpstream = fopen(cp_file_name,"rb");
    if (cpstream == NULL)
    {
        fprintf(stderr, "ERROR! Unable to open the file: %s\n", cp_file_name);
        exit(EXIT_FAILURE);
    }
    else
    {
        fprintf(stderr, "* Index file found. Loading index from %s\n", cp_file_name);
    }
    // Every structure below, from the checkpoints to the sidecars, must come from this one version of the
    // BWT file. The sidecars check the files' contents when their identity has changed (a copy, or another
    // node); a file rewritten in place while this run loads it fails the comparison at the end.
    const auto bwt_opened = paired_fm::reference_file_stamp(fileno(cpstream));

#if BWAOPT_HAVE_CROSS_WITNESS
    auto *witness_binding = cross_witness::loading_reference;
    if (witness_binding) witness_binding->begin_bwt(this, fileno(cpstream), nthreads);
#endif
    err_fread_noeof(&reference_seq_len, sizeof(int64_t), 1, cpstream);
    assert(reference_seq_len > 0);
    assert(reference_seq_len <= 0x7fffffffffL);

    fprintf(stderr, "* Reference seq len for bi-index = %ld\n", reference_seq_len);

    // create checkpointed occ
    int64_t cp_occ_size = (reference_seq_len >> CP_SHIFT) + 1;
    cp_occ = NULL;

    err_fread_noeof(&count[0], sizeof(int64_t), 5, cpstream);
    fm_core::reset();
    // BWAOPT_FM_CORE: the checkpoints (and the packed reference) mapped shared from the fm-core sidecar,
    // else a private copy read from the index.
    if (const char *core = getenv("BWAOPT_FM_CORE"); core && *core && strcmp(core, "0") != 0) {
        char pac_file_name[PATH_MAX];
        strcpy_s(pac_file_name, PATH_MAX, ref_file_name);
        strcat_s(pac_file_name, PATH_MAX, ".pac");
        const char *failure = fm_core::load(core, fileno(cpstream), reference_seq_len, count, pac_file_name,
                                            nthreads);
        if (failure) fprintf(stderr, "[fm-core] not used: %s (%s); reading the index\n", failure, core);
        else cp_occ = (CP_OCC *)fm_core::take_checkpoints();
    }
    if (cp_occ) {
        if (fseeko(cpstream, off_t(fm_core::bwt_header_bytes + sizeof(CP_OCC) * cp_occ_size), SEEK_SET)) {
            perror("Index fseeko");
            exit(EXIT_FAILURE);
        }
    } else {
        if ((cp_occ = (CP_OCC *)index_thp::allocate(index_thp::cp, cp_occ_size * sizeof(CP_OCC))) == NULL) {
            fprintf(stderr, "ERROR! unable to allocated cp_occ memory\n");
            exit(EXIT_FAILURE);
        }
        index_read(cpstream, cp_occ, sizeof(CP_OCC) * cp_occ_size, nthreads);
    }
    int64_t ii = 0;
    for(ii = 0; ii < 5; ii++)// update read count structure
    {
        count[ii] = count[ii] + 1;
    }

    #if SA_COMPRESSION
    bool sampled = !packed_locate::requested();
    if (!sampled) {
        try {
            text_samples_ = packed_locate::read(cpstream, file_name, reference_seq_len, nthreads);
            const auto *packed = packed_locate::index(text_samples_.get());
            sentinel_index = packed->sentinel();
            std::fprintf(stderr, "[full-locate-only] rows=%ld sa_bytes=%zu rank_bytes=0 seed_bytes=0 "
                         "internal_seed_bytes=0 seed_k=%u legacy_cp_bytes=%zu legacy_sample_bytes=0\n",
                         reference_seq_len, packed->locate_bytes(), packed->seed_table_k(),
                         sizeof(CP_OCC) * size_t(cp_occ_size));
        } catch (const std::exception &error) {
            // BWAOPT_FULL_INDEX_OPTIONAL=1 (the launcher's automatic choice):
            // an image that cannot be used leaves the sampled route, which
            // gives the same output. The failed load set no index state
            // (text_samples_ is assigned only on success, and the legacy file
            // is read with pread, which leaves its stream position).
            const char *optional = std::getenv("BWAOPT_FULL_INDEX_OPTIONAL");
            if (!optional || std::strcmp(optional, "1") != 0) {
                std::fprintf(stderr, "[full-index] cannot load requested index: %s\n", error.what());
                std::exit(EXIT_FAILURE);
            }
            std::fprintf(stderr, "[full-index] not used: %s; using the sampled suffix array\n", error.what());
            text_samples_.reset();
            sampled = true;
        }
    }
    if (sampled) {
        try_load_text_sa(cpstream, nthreads);
    }
    if (!text_samples_) {
        const int64_t legacy_samples = (reference_seq_len >> SA_COMPX) + 1;
        sa_ms_byte = (int8_t *)index_malloc(legacy_samples * sizeof(int8_t));
        sa_ls_word = (uint32_t *)index_malloc(legacy_samples * sizeof(uint32_t));
        index_read(cpstream, sa_ms_byte, sizeof(int8_t) * legacy_samples, nthreads);
        index_read(cpstream, sa_ls_word, sizeof(uint32_t) * legacy_samples, nthreads);
        err_fread_noeof(&sentinel_index, sizeof(int64_t), 1, cpstream);
    }
    fprintf(stderr, "* sentinel-index: %ld\n", sentinel_index);
    #else
    sa_ms_byte = (int8_t *)index_malloc(reference_seq_len * sizeof(int8_t));
    sa_ls_word = (uint32_t *)index_malloc(reference_seq_len * sizeof(uint32_t));
    index_read(cpstream, sa_ms_byte, sizeof(int8_t) * reference_seq_len, nthreads);
    index_read(cpstream, sa_ls_word, sizeof(uint32_t) * reference_seq_len, nthreads);
    sentinel_index = -1;
    #endif
    int64_t x;
    #if !SA_COMPRESSION
    for(x = 0; x < reference_seq_len; x++)
    {
        // fprintf(stderr, "x: %ld\n", x);
        #if SA_COMPRESSION
        if(get_sa_entry_compressed(x) == 0) {
            sentinel_index = x;
            break;
        }
        #else
        if(get_sa_entry(x) == 0) {
            sentinel_index = x;
            break;
        }
        #endif
    }
    fprintf(stderr, "\nsentinel_index: %ld\n", x);    
    #endif

    if (const char *sidecar = getenv("BWAOPT_REPEAT_PREFIX"); sidecar && *sidecar) {
        struct stat identity;
        auto *annotation = new (std::nothrow) repeat_prefix::Annotation;
        bool mapped = false;
        const bool huge = index_thp::requested(index_thp::rp);
        if (const char *proof = getenv("BWAOPT_REPEAT_PREFIX_MMAP"); huge && proof && *proof) {
            fprintf(stderr, "[REPEAT-PREFIX-MAP] storage=copy reason=thp\n");
        } else if (proof && *proof && annotation) {
            const char *reason = "unsupported";
#if defined(__linux__) && defined(MADV_POPULATE_READ)
            mapped = annotation->load_mapped(sidecar, proof, reference_seq_len, sentinel_index,
                                             fileno(cpstream), nthreads, expanded_reference::populate, reason);
#endif
            if (mapped)
                fprintf(stderr, "[REPEAT-PREFIX-MAP] storage=mmap\n");
            else
                fprintf(stderr, "[REPEAT-PREFIX-MAP] storage=copy reason=%s\n", reason);
        }
        if (annotation && (mapped || (!fstat(fileno(cpstream), &identity) &&
            annotation->load(sidecar, reference_seq_len, sentinel_index, identity, nthreads, nullptr,
                             fileno(cpstream))))) {
            repeat_annotation = annotation;
            if (packed_locate::is_packed(text_samples_.get()))
                fprintf(stderr, "[REPEAT-PREFIX] enabled %s witness=full-sa\n", sidecar);
            else if (text_samples_)
                fprintf(stderr, "[REPEAT-PREFIX] enabled %s witness=text-sa stride=%u\n",
                        sidecar, text_samples_->stride());
            else
                fprintf(stderr, "[REPEAT-PREFIX] enabled %s witness=legacy\n", sidecar);
        } else {
            delete annotation;
            fprintf(stderr, "[REPEAT-PREFIX] using native reseeding, invalid or missing %s\n", sidecar);
        }
    }
#if BWAOPT_HAVE_CROSS_WITNESS
    if (witness_binding)
        witness_binding->finish_bwt(this, fileno(cpstream), reference_seq_len, sentinel_index,
                                    packed_locate::supports_witness(text_samples_.get()) && repeat_annotation);
#endif
    if (paired_fm::reference_file_stamp(fileno(cpstream)) != bwt_opened) {
        fprintf(stderr, "ERROR! %s changed while the index was loaded\n", cp_file_name);
        exit(EXIT_FAILURE);
    }
    fclose(cpstream);

    fprintf(stderr, "* Count:\n");
    for(x = 0; x < 5; x++)
    {
        fprintf(stderr, "%ld,\t%lu\n", x, (unsigned long)count[x]);
    }
    fprintf(stderr, "\n");  

    fprintf(stderr, "* Reading other elements of the index from files %s\n",
            ref_file_name);
    bwa_idx_load_ele(ref_file_name, BWA_IDX_ALL, nthreads);
    // All or nothing: if the index loader rejected the sidecar's packed reference, the checkpoints are
    // read from the index too.
    if (fm_core::checkpoints_rejected()) {
        const int64_t cp_occ_size = (reference_seq_len >> CP_SHIFT) + 1;
        FILE *bwt = fopen(cp_file_name, "rb");
        CP_OCC *copy = (CP_OCC *)index_thp::allocate(index_thp::cp, cp_occ_size * sizeof(CP_OCC));
        if (!bwt || !copy || fseeko(bwt, off_t(fm_core::bwt_header_bytes), SEEK_SET)) {
            fprintf(stderr, "ERROR! unable to read the FM checkpoints from %s\n", cp_file_name);
            exit(EXIT_FAILURE);
        }
        index_read(bwt, copy, sizeof(CP_OCC) * cp_occ_size, nthreads);
        fclose(bwt);
        CP_OCC *mapped = cp_occ;
        cp_occ = copy;
        index_thp::release(mapped);
    }

    fprintf(stderr, "* Done reading Index!!\n");
}

void FMI_search::getSMEMsOnePosOneThread(uint8_t *enc_qdb,
                                         int32_t *query_pos_array,
                                         int32_t *min_intv_array,
                                         int32_t *rid_array,
                                         int32_t numReads,
                                         int32_t batch_size,
                                         const bseq1_t *seq_,
                                         int32_t *query_cum_len_ar,
                                         int32_t max_readlength,
                                         int32_t minSeedLen,
                                         SMEM *matchArray,
                                         int64_t *__numTotalSmem)
{
    int64_t numTotalSmem = *__numTotalSmem;
    SMEM prevArray[max_readlength];

    uint32_t i;
    // Perform SMEM for original reads
    for(i = 0; i < numReads; i++)
    {
        int x = query_pos_array[i];
        int32_t rid = rid_array[i];
        int next_x = x + 1;

        int readlength = seq_[rid].l_seq;
        int offset = query_cum_len_ar[rid];
        // uint8_t a = enc_qdb[rid * readlength + x];
        uint8_t a = enc_qdb[offset + x];

        if(a < 4)
        {
            SMEM smem;
            smem.rid = rid;
            smem.m = x;
            smem.n = x;
            smem.k = count[a];
            smem.l = count[3 - a];
            smem.s = count[a+1] - count[a];
            int numPrev = 0;
            
            int j;
            for(j = x + 1; j < readlength; j++)
            {
                // a = enc_qdb[rid * readlength + j];
                a = enc_qdb[offset + j];
                next_x = j + 1;
                if(a < 4)
                {
                    SMEM smem_ = smem;

                    // Forward extension is backward extension with the BWT of reverse complement
                    smem_.k = smem.l;
                    smem_.l = smem.k;
                    SMEM newSmem_ = backwardExt(smem_, 3 - a);
                    //SMEM newSmem_ = forwardExt(smem_, 3 - a);
                    SMEM newSmem = newSmem_;
                    newSmem.k = newSmem_.l;
                    newSmem.l = newSmem_.k;
                    newSmem.n = j;

                    int32_t s_neq_mask = newSmem.s != smem.s;

                    prevArray[numPrev] = smem;
                    numPrev += s_neq_mask;
                    if(newSmem.s < min_intv_array[i])
                    {
                        next_x = j;
                        break;
                    }
                    smem = newSmem;
#ifdef ENABLE_PREFETCH
                    _mm_prefetch((const char *)(&cp_occ[(smem.k) >> CP_SHIFT]), _MM_HINT_T0);
                    _mm_prefetch((const char *)(&cp_occ[(smem.l) >> CP_SHIFT]), _MM_HINT_T0);
#endif
                }
                else
                {
                    break;
                }
            }
            if(smem.s >= min_intv_array[i])
            {

                prevArray[numPrev] = smem;
                numPrev++;
            }

            SMEM *prev;
            prev = prevArray;

            int p;
            for(p = 0; p < (numPrev/2); p++)
            {
                SMEM temp = prev[p];
                prev[p] = prev[numPrev - p - 1];
                prev[numPrev - p - 1] = temp;
            }

            // Backward search
            int cur_j = readlength;
            for(j = x - 1; j >= 0; j--)
            {
                int numCurr = 0;
                int curr_s = -1;
                // a = enc_qdb[rid * readlength + j];
                a = enc_qdb[offset + j];

                if(a > 3)
                {
                    break;
                }
                for(p = 0; p < numPrev; p++)
                {
                    SMEM smem = prev[p];
                    SMEM newSmem = backwardExt(smem, a);
                    newSmem.m = j;

                    if((newSmem.s < min_intv_array[i]) && ((smem.n - smem.m + 1) >= minSeedLen))
                    {
                        cur_j = j;

                        matchArray[numTotalSmem++] = smem;
                        break;
                    }
                    if((newSmem.s >= min_intv_array[i]) && (newSmem.s != curr_s))
                    {
                        curr_s = newSmem.s;
                        prev[numCurr++] = newSmem;
#ifdef ENABLE_PREFETCH
                        _mm_prefetch((const char *)(&cp_occ[(newSmem.k) >> CP_SHIFT]), _MM_HINT_T0);
                        _mm_prefetch((const char *)(&cp_occ[(newSmem.k + newSmem.s) >> CP_SHIFT]), _MM_HINT_T0);
#endif
                        break;
                    }
                }
                p++;
                for(; p < numPrev; p++)
                {
                    SMEM smem = prev[p];

                    SMEM newSmem = backwardExt(smem, a);
                    newSmem.m = j;


                    if((newSmem.s >= min_intv_array[i]) && (newSmem.s != curr_s))
                    {
                        curr_s = newSmem.s;
                        prev[numCurr++] = newSmem;
#ifdef ENABLE_PREFETCH
                        _mm_prefetch((const char *)(&cp_occ[(newSmem.k) >> CP_SHIFT]), _MM_HINT_T0);
                        _mm_prefetch((const char *)(&cp_occ[(newSmem.k + newSmem.s) >> CP_SHIFT]), _MM_HINT_T0);
#endif
                    }
                }
                numPrev = numCurr;
                if(numCurr == 0)
                {
                    break;
                }
            }
            if(numPrev != 0)
            {
                SMEM smem = prev[0];
                if(((smem.n - smem.m + 1) >= minSeedLen))
                {

                    matchArray[numTotalSmem++] = smem;
                }
                numPrev = 0;
            }
        }
        query_pos_array[i] = next_x;
    }
    (*__numTotalSmem) = numTotalSmem;
}

void FMI_search::getSMEMsAllPosOneThread(uint8_t *enc_qdb,
                                         int32_t *min_intv_array,
                                         int32_t *rid_array,
                                         int32_t numReads,
                                         int32_t batch_size,
                                         const bseq1_t *seq_,
                                         int32_t *query_cum_len_ar,
                                         int32_t max_readlength,
                                         int32_t minSeedLen,
                                         SMEM *matchArray,
                                         int64_t *__numTotalSmem)
{
    int32_t *query_pos_array = (int32_t *)_mm_malloc(numReads * sizeof(int32_t), 64);
    
    int32_t i;
    for(i = 0; i < numReads; i++)
        query_pos_array[i] = 0;

    int32_t numActive = numReads;
    (*__numTotalSmem) = 0;

    do
    {
        int32_t head = 0;
        int32_t tail = 0;
        for(head = 0; head < numActive; head++)
        {
            int readlength = seq_[rid_array[head]].l_seq;
            if(query_pos_array[head] < readlength)
            {
                rid_array[tail] = rid_array[head];
                query_pos_array[tail] = query_pos_array[head];
                min_intv_array[tail] = min_intv_array[head];
                tail++;             
            }               
        }
        getSMEMsOnePosOneThread(enc_qdb,
                                query_pos_array,
                                min_intv_array,
                                rid_array,
                                tail,
                                batch_size,
                                seq_,
                                query_cum_len_ar,
                                max_readlength,
                                minSeedLen,
                                matchArray,
                                __numTotalSmem);
        numActive = tail;
    } while(numActive > 0);

    _mm_free(query_pos_array);
}

int64_t FMI_search::bwtSeedStrategyAllPosOneThread(uint8_t *enc_qdb,
                                                   int32_t *max_intv_array,
                                                   int32_t numReads,
                                                   const bseq1_t *seq_,
                                                   int32_t *query_cum_len_ar,
                                                   int32_t minSeedLen,
                                                   SMEM *matchArray)
{
    int32_t i;

    int64_t numTotalSeed = 0;

    for(i = 0; i < numReads; i++)
    {
        int readlength = seq_[i].l_seq;
        int32_t x = 0;  // stock: int16_t (UB for reads >= 32768 bp)
        while(x < readlength)
        {
            int next_x = x + 1;

            // Forward search
            SMEM smem;
            smem.rid = i;
            smem.m = x;
            smem.n = x;
            
            int offset = query_cum_len_ar[i];
            uint8_t a = enc_qdb[offset + x];
            // uint8_t a = enc_qdb[i * readlength + x];

            if(a < 4)
            {
                smem.k = count[a];
                smem.l = count[3 - a];
                smem.s = count[a+1] - count[a];


                int j;
                for(j = x + 1; j < readlength; j++)
                {
                    next_x = j + 1;
                    // a = enc_qdb[i * readlength + j];
                    a = enc_qdb[offset + j];
                    if(a < 4)
                    {
                        SMEM smem_ = smem;

                        // Forward extension is backward extension with the BWT of reverse complement
                        smem_.k = smem.l;
                        smem_.l = smem.k;
                        SMEM newSmem_ = backwardExt(smem_, 3 - a);
                        //SMEM smem = backwardExt(smem, 3 - a);
                        //smem.n = j;
                        SMEM newSmem = newSmem_;
                        newSmem.k = newSmem_.l;
                        newSmem.l = newSmem_.k;
                        newSmem.n = j;
                        smem = newSmem;
#ifdef ENABLE_PREFETCH
                        _mm_prefetch((const char *)(&cp_occ[(smem.k) >> CP_SHIFT]), _MM_HINT_T0);
                        _mm_prefetch((const char *)(&cp_occ[(smem.l) >> CP_SHIFT]), _MM_HINT_T0);
#endif


                        if((smem.s < max_intv_array[i]) && ((smem.n - smem.m + 1) >= minSeedLen))
                        {

                            if(smem.s > 0)
                            {
                                matchArray[numTotalSeed++] = smem;
                            }
                            break;
                        }
                    }
                    else
                    {

                        break;
                    }
                }

            }
            x = next_x;
        }
    }
    return numTotalSeed;
}


void FMI_search::getSMEMs(uint8_t *enc_qdb,
        int32_t numReads,
        int32_t batch_size,
        int32_t readlength,
        int32_t minSeedLen,
        int32_t nthreads,
        SMEM *matchArray,
        int64_t *numTotalSmem)
{
    SMEM *prevArray = (SMEM *)_mm_malloc(nthreads * readlength * sizeof(SMEM), 64);
    SMEM *currArray = (SMEM *)_mm_malloc(nthreads * readlength * sizeof(SMEM), 64);


// #pragma omp parallel num_threads(nthreads)
    {
        int tid = 0; //omp_get_thread_num();   // removed omp
        numTotalSmem[tid] = 0;
        SMEM *myPrevArray = prevArray + tid * readlength;
        SMEM *myCurrArray = prevArray + tid * readlength;

        int32_t perThreadQuota = (numReads + (nthreads - 1)) / nthreads;
        int32_t first = tid * perThreadQuota;
        int32_t last  = (tid + 1) * perThreadQuota;
        if(last > numReads) last = numReads;
        SMEM *myMatchArray = matchArray + first * readlength;

        uint32_t i;
        // Perform SMEM for original reads
        for(i = first; i < last; i++)
        {
            int x = readlength - 1;
            int numPrev = 0;
            int numSmem = 0;

            while (x >= 0)
            {
                // Forward search
                SMEM smem;
                smem.rid = i;
                smem.m = x;
                smem.n = x;
                uint8_t a = enc_qdb[i * readlength + x];

                if(a > 3)
                {
                    x--;
                    continue;
                }
                smem.k = count[a];
                smem.l = count[3 - a];
                smem.s = count[a+1] - count[a];

                int j;
                for(j = x + 1; j < readlength; j++)
                {
                    a = enc_qdb[i * readlength + j];
                    if(a < 4)
                    {
                        SMEM smem_ = smem;

                        // Forward extension is backward extension with the BWT of reverse complement
                        smem_.k = smem.l;
                        smem_.l = smem.k;
                        SMEM newSmem_ = backwardExt(smem_, 3 - a);
                        SMEM newSmem = newSmem_;
                        newSmem.k = newSmem_.l;
                        newSmem.l = newSmem_.k;
                        newSmem.n = j;

                        if(newSmem.s != smem.s)
                        {
                            myPrevArray[numPrev] = smem;
                            numPrev++;
                        }
                        smem = newSmem;
                        if(newSmem.s == 0)
                        {
                            break;
                        }
                    }
                    else
                    {
                        myPrevArray[numPrev] = smem;
                        numPrev++;
                        break;
                    }
                }
                if(smem.s != 0)
                {
                    myPrevArray[numPrev++] = smem;
                }

                SMEM *curr, *prev;
                prev = myPrevArray;
                curr = myCurrArray;

                int p;
                for(p = 0; p < (numPrev/2); p++)
                {
                    SMEM temp = prev[p];
                    prev[p] = prev[numPrev - p - 1];
                    prev[numPrev - p - 1] = temp;
                }

                int next_x = x - 1;

                // Backward search
                int cur_j = readlength;
                for(j = x - 1; j >= 0; j--)
                {
                    int numCurr = 0;
                    int curr_s = -1;
                    a = enc_qdb[i * readlength + j];
                    //printf("a = %d\n", a);
                    if(a > 3)
                    {
                        next_x = j - 1;
                        break;
                    }
                    for(p = 0; p < numPrev; p++)
                    {
                        SMEM smem = prev[p];
                        SMEM newSmem = backwardExt(smem, a);
                        newSmem.m = j;

                        if(newSmem.s == 0)
                        {
                            if((numCurr == 0) && (j < cur_j))
                            {
                                cur_j = j;
                                if((smem.n - smem.m + 1) >= minSeedLen)
                                    myMatchArray[numTotalSmem[tid] + numSmem++] = smem;
                            }
                        }
                        if((newSmem.s != 0) && (newSmem.s != curr_s))
                        {
                            curr_s = newSmem.s;
                            curr[numCurr++] = newSmem;
                        }
                    }
                    SMEM *temp = prev;
                    prev = curr;
                    curr = temp;
                    numPrev = numCurr;
                    if(numCurr == 0)
                    {
                        next_x = j;
                        break;
                    }
                    else
                    {
                        next_x = j - 1;
                    }
                }
                if(numPrev != 0)
                {
                    SMEM smem = prev[0];
                    if((smem.n - smem.m + 1) >= minSeedLen)
                        myMatchArray[numTotalSmem[tid] + numSmem++] = smem;
                    numPrev = 0;
                }
                x = next_x;
            }
            numTotalSmem[tid] += numSmem;
        }
    }

    _mm_free(prevArray);
    _mm_free(currArray);
}


int compare_smem(const void *a, const void *b)
{
    SMEM *pa = (SMEM *)a;
    SMEM *pb = (SMEM *)b;

    if(pa->rid < pb->rid)
        return -1;
    if(pa->rid > pb->rid)
        return 1;

    if(pa->m < pb->m)
        return -1;
    if(pa->m > pb->m)
        return 1;
    if(pa->n > pb->n)
        return -1;
    if(pa->n < pb->n)
        return 1;
    return 0;
}

void FMI_search::sortSMEMs(SMEM *matchArray,
        int64_t numTotalSmem[],
        int32_t numReads,
        int32_t readlength,
        int nthreads)
{
    int tid;
    int32_t perThreadQuota = (numReads + (nthreads - 1)) / nthreads;
    for(tid = 0; tid < nthreads; tid++)
    {
        int32_t first = tid * perThreadQuota;
        SMEM *myMatchArray = matchArray + first * readlength;
        qsort(myMatchArray, numTotalSmem[tid], sizeof(SMEM), compare_smem);
    }
}


SMEM FMI_search::backwardExt(SMEM smem, uint8_t a)
{
    //beCalls++;
    uint8_t b;

    int64_t k[4], l[4], s[4];
    for(b = 0; b < 4; b++)
    {
        int64_t sp = (int64_t)(smem.k);
        int64_t ep = (int64_t)(smem.k) + (int64_t)(smem.s);
        GET_OCC(sp, b, occ_id_sp, y_sp, occ_sp, one_hot_bwt_str_c_sp, match_mask_sp);
        GET_OCC(ep, b, occ_id_ep, y_ep, occ_ep, one_hot_bwt_str_c_ep, match_mask_ep);
        k[b] = count[b] + occ_sp;
        s[b] = occ_ep - occ_sp;
    }

    int64_t sentinel_offset = 0;
    if((smem.k <= sentinel_index) && ((smem.k + smem.s) > sentinel_index)) sentinel_offset = 1;
    l[3] = smem.l + sentinel_offset;
    l[2] = l[3] + s[3];
    l[1] = l[2] + s[2];
    l[0] = l[1] + s[1];

    smem.k = k[a];
    smem.l = l[a];
    smem.s = s[a];
    return smem;
}

int64_t FMI_search::get_sa_entry(int64_t pos)
{
    if (const auto *packed = packed_locate::index(text_samples_.get()))
        return packed->true_position(static_cast<paired_fm::Row>(pos) << SA_COMPX);
    if (text_samples_)
        return text_samples_->true_position(text_sa_view(), static_cast<paired_fm::Row>(pos) << SA_COMPX);
    int64_t sa_entry = sa_ms_byte[pos];
    sa_entry = sa_entry << 32;
    sa_entry = sa_entry + sa_ls_word[pos];
    return sa_entry;
}

void FMI_search::get_sa_entries(int64_t *posArray, int64_t *coordArray, uint32_t count, int32_t nthreads)
{
    uint32_t i;
// #pragma omp parallel for num_threads(nthreads)
    for(i = 0; i < count; i++)
    {
        int64_t pos = posArray[i];
        const int64_t sa_entry = get_sa_entry(pos);
        //_mm_prefetch((const char *)(sa_ms_byte + pos + SAL_PFD), _MM_HINT_T0);
        coordArray[i] = sa_entry;
    }
}

void FMI_search::get_sa_entries(SMEM *smemArray, int64_t *coordArray, int32_t *coordCountArray, uint32_t count, int32_t max_occ)
{
    uint32_t i;
    int32_t totalCoordCount = 0;
    for(i = 0; i < count; i++)
    {
        int32_t c = 0;
        SMEM smem = smemArray[i];
        int64_t hi = smem.k + smem.s;
        int64_t step = (smem.s > max_occ) ? smem.s / max_occ : 1;
        int64_t j;
        for(j = smem.k; (j < hi) && (c < max_occ); j+=step, c++)
        {
            int64_t pos = j;
            const int64_t sa_entry = get_sa_entry(pos);
            //_mm_prefetch((const char *)(sa_ms_byte + pos + SAL_PFD * step), _MM_HINT_T0);
            coordArray[totalCoordCount + c] = sa_entry;
        }
        coordCountArray[i] = c;
        totalCoordCount += c;
    }
}

// sa_compression
int64_t FMI_search::get_sa_entry_compressed(int64_t pos, int tid)
{
    if (const auto *packed = packed_locate::index(text_samples_.get()))
        return packed->true_position(pos);
    if (text_samples_)
        return text_samples_->true_position(text_sa_view(), pos);
    if ((pos & SA_COMPX_MASK) == 0) {
        
        #if  SA_COMPRESSION
        int64_t sa_entry = sa_ms_byte[pos >> SA_COMPX];
        #else
        int64_t sa_entry = sa_ms_byte[pos];     // simulation
        #endif
        
        sa_entry = sa_entry << 32;
        
        #if  SA_COMPRESSION
        sa_entry = sa_entry + sa_ls_word[pos >> SA_COMPX];
        #else
        sa_entry = sa_entry + sa_ls_word[pos];   // simulation
        #endif
        
        return sa_entry;        
    }
    else {
        // tprof[MEM_CHAIN][tid] ++;
        int64_t offset = 0; 
        int64_t sp = pos;
        while(true)
        {
            int64_t occ_id_pp_ = sp >> CP_SHIFT;
            int64_t y_pp_ = CP_BLOCK_SIZE - (sp & CP_MASK) - 1; 
            uint64_t *one_hot_bwt_str = cp_occ[occ_id_pp_].one_hot_bwt_str;
            uint8_t b;

            if((one_hot_bwt_str[0] >> y_pp_) & 1)
                b = 0;
            else if((one_hot_bwt_str[1] >> y_pp_) & 1)
                b = 1;
            else if((one_hot_bwt_str[2] >> y_pp_) & 1)
                b = 2;
            else if((one_hot_bwt_str[3] >> y_pp_) & 1)
                b = 3;
            else
                b = 4;

            if (b == 4) {
                return offset;
            }

            GET_OCC(sp, b, occ_id_sp, y_sp, occ_sp, one_hot_bwt_str_c_sp, match_mask_sp);

            sp = count[b] + occ_sp;
            
            offset ++;
            // tprof[ALIGN1][tid] ++;
            if ((sp & SA_COMPX_MASK) == 0) break;
        }
        // assert((reference_seq_len >> SA_COMPX) - 1 >= (sp >> SA_COMPX));
        #if  SA_COMPRESSION
        int64_t sa_entry = sa_ms_byte[sp >> SA_COMPX];
        #else
        int64_t sa_entry = sa_ms_byte[sp];      // simultion
        #endif
        
        sa_entry = sa_entry << 32;

        #if  SA_COMPRESSION
        sa_entry = sa_entry + sa_ls_word[sp >> SA_COMPX];
        #else
        sa_entry = sa_entry + sa_ls_word[sp];      // simulation
        #endif
        
        sa_entry += offset;
        return sa_entry;
    }
}

void FMI_search::get_sa_entries(SMEM *smemArray, int64_t *coordArray, int32_t *coordCountArray, uint32_t count, int32_t max_occ, int tid)
{
    
    uint32_t i;
    int32_t totalCoordCount = 0;
    for(i = 0; i < count; i++)
    {
        int32_t c = 0;
        SMEM smem = smemArray[i];
        int64_t hi = smem.k + smem.s;
        int64_t step = (smem.s > max_occ) ? smem.s / max_occ : 1;
        int64_t j;
        for(j = smem.k; (j < hi) && (c < max_occ); j+=step, c++)
        {
            int64_t pos = j;
            int64_t sa_entry = get_sa_entry_compressed(pos, tid);
            coordArray[totalCoordCount + c] = sa_entry;
        }
        // coordCountArray[i] = c;
        *coordCountArray += c;
        totalCoordCount += c;
    }
}

// SA_COPMRESSION w/ PREFETCH
// Keep the LF and sample/sentinel semantics in sync with the interleaved walk
// in get_sa_entries_prefetch. This function is the frozen unit-test oracle.
int64_t FMI_search::call_one_step(int64_t pos, int64_t &sa_entry, int64_t &offset)
{
    if (const auto *packed = packed_locate::index(text_samples_.get())) {
        sa_entry = packed->locate(pos);
        return 1;
    }
    if ((pos & SA_COMPX_MASK) == 0) {        
        sa_entry = get_sa_entry(pos >> SA_COMPX);
        // return sa_entry;
        return 1;
    }
    else {
        // int64_t offset = 0; 
        int64_t sp = pos;

        int64_t occ_id_pp_ = sp >> CP_SHIFT;
        int64_t y_pp_ = CP_BLOCK_SIZE - (sp & CP_MASK) - 1; 
        uint64_t *one_hot_bwt_str = cp_occ[occ_id_pp_].one_hot_bwt_str;
        uint8_t b;

        if((one_hot_bwt_str[0] >> y_pp_) & 1)
            b = 0;
        else if((one_hot_bwt_str[1] >> y_pp_) & 1)
            b = 1;
        else if((one_hot_bwt_str[2] >> y_pp_) & 1)
            b = 2;
        else if((one_hot_bwt_str[3] >> y_pp_) & 1)
            b = 3;
        else
            b = 4;
        if (b == 4) {
            sa_entry = 0;
            return 1;
        }
        
        GET_OCC(sp, b, occ_id_sp, y_sp, occ_sp, one_hot_bwt_str_c_sp, match_mask_sp);
        
        sp = count[b] + occ_sp;
        
        offset ++;
        if ((sp & SA_COMPX_MASK) == 0) {
    
            sa_entry = get_sa_entry(sp >> SA_COMPX);
            
            sa_entry += offset;
            // return sa_entry;
            return 1;
        }
        else {
            sa_entry = sp;
            return 0;
        }
    } // else
}

static constexpr int SA_PREFETCH_DEPTH = 20;
void FMI_search::get_sa_entries_prefetch(SMEM *smemArray, int64_t *coordArray,
                                         int64_t *coordCountArray, int64_t count,
                                         const int32_t max_occ, int tid, int64_t &id_)
{
    auto &cache = sa_lookup::row_cache();
    cache.begin_read();
    const auto *text_samples = text_samples_.get();
    const auto *packed = packed_locate::index(text_samples);
    const auto legacy = text_samples && !packed ? text_sa_view() : paired_fm::LegacyView{};

    size_t requested = 0;
    for (int64_t i = 0; i < count; ++i)
        requested = mech_add(requested, sa_lookup::emitted_count(smemArray[i].s, max_occ));
    if (requested == 0) return;
    if (requested > PTRDIFF_MAX / sizeof(*coordArray) ||
        *coordCountArray > INT64_MAX - static_cast<int64_t>(requested)) {
        fprintf(stderr, "SA coordinate count overflow\n");
        exit(EXIT_FAILURE);
    }
    *coordCountArray += static_cast<int64_t>(requested);
    if (id_ > INT64_MAX - static_cast<int64_t>(requested)) {
        fprintf(stderr, "SA request count overflow\n");
        exit(EXIT_FAILURE);
    }
    id_ += static_cast<int64_t>(requested);
    constexpr bool force_scalar = false;

#if BWAOPT_HAVE_CROSS_WITNESS
    const bool reuse = cross_witness::block && cross_witness::block->owner == this && text_samples;
#endif
    auto enumerate = [&](auto begin_read, auto emit) {
        size_t slot = 0;
        for (int64_t i = 0; i < count; ++i) {
            const SMEM &smem = smemArray[i];
            if (i != 0 && smem.rid != smemArray[i - 1].rid) begin_read();
            const int32_t n = sa_lookup::emitted_count(smem.s, max_occ);
#if BWAOPT_HAVE_CROSS_WITNESS
            if (reuse && n == 1 && smem.s == 1) {
                const int64_t p = cross_witness::known(smem);
                if (p >= 0) {
                    coordArray[slot++] = uint64_t(p) < text_samples->legacy_cutoff() ? 0 : p;
                    continue;
                }
            }
#endif
            const int64_t step = smem.s > max_occ ? smem.s / max_occ : 1;
            for (int32_t j = 0; j < n; ++j)
                emit(smem.k + j * step, slot++);
        }
    };

    if (packed) {
        if (!force_scalar && requested <= INT32_MAX) {
            sa_lookup::FullSAQueue<paired_fm::FullIndex> queue(*packed, coordArray);
            enumerate([] {}, [&](int64_t row, size_t slot) {
                // The enumerator already projected every direct witness tag.
                if (row < 0) std::abort();
                queue.push(row, slot);
            });
            queue.finish();
        } else {
            enumerate([] {}, [&](int64_t row, size_t slot) {
                if (row < 0) std::abort();
                coordArray[slot] = packed->locate(row);
            });
        }
        return;
    }

    std::unique_ptr<void, decltype(&_mm_free)> oversized(nullptr, _mm_free);
    int64_t *pos_ar = nullptr;
    if (!force_scalar && requested <= INT32_MAX && requested <= SIZE_MAX / (2 * sizeof(int64_t))) {
        const size_t bytes = requested * (2 * sizeof(int64_t));
        if (requested <= sa_lookup::retained_slots) {
            if (cache.requests.try_reserve(bytes))
                pos_ar = static_cast<int64_t *>(cache.requests.data);
        } else {
            oversized.reset(_mm_malloc(bytes, 64));
            pos_ar = static_cast<int64_t *>(oversized.get());
        }
    }
    if (!pos_ar) {
        enumerate([] {}, [&](int64_t row, size_t slot) {
            if (text_samples) {
                coordArray[slot] = text_samples->locate(legacy, row);
                return;
            }
            int64_t value, offset = 0;
            while (!call_one_step(row, value, offset)) row = value;
            coordArray[slot] = value;
        });
        return;
    }
    int64_t *map_ar = pos_ar + requested;

    // Unique walks grow from the start of the arrays, pending copies from the
    // end. Each request occupies one entry and copies always name a walk slot.
    size_t duplicate_begin = requested;
    int id = 0;
    enumerate([&] { cache.begin_read(); }, [&](int64_t row, size_t slot) {
        const uint32_t h = (uint32_t)(((uint64_t) row * 0x9E3779B97F4A7C15ULL) >> (64 - sa_lookup::RowCache::bits));
        const int32_t output_slot = static_cast<int32_t>(slot);
        if (cache.duplicate_count < sa_lookup::RowCache::duplicate_limit &&
            cache.row_epoch[h] == cache.epoch && cache.row[h] == row) {
            ++cache.duplicate_count;
            --duplicate_begin;
            pos_ar[duplicate_begin] = cache.slot[h];
            map_ar[duplicate_begin] = output_slot;
            return;
        }
        cache.row_epoch[h] = cache.epoch;
        cache.row[h] = row;
        cache.slot[h] = output_slot;
        pos_ar[id] = row;
        map_ar[id++] = output_slot;
    });
    
    if (text_samples)
        text_samples->locate_grouped(legacy, pos_ar, map_ar, id, coordArray);
    else {
    const int32_t sa_batch_size = SA_PREFETCH_DEPTH;
    int64_t working_set[sa_batch_size], map_pos[sa_batch_size];;
    int64_t offset[sa_batch_size] = {-1};
    
    int i = 0, j = 0;    
    while(i<id && j<sa_batch_size)
    {
        int64_t pos =  pos_ar[i];
        working_set[j] = pos;
        map_pos[j] = map_ar[i];
        offset[j] = 0;
        
        if ((pos & SA_COMPX_MASK) == 0) {
            _mm_prefetch(&sa_ms_byte[pos >> SA_COMPX], _MM_HINT_T0);
            _mm_prefetch(&sa_ls_word[pos >> SA_COMPX], _MM_HINT_T0);
        }
        else {
            int64_t occ_id_pp_ = pos >> CP_SHIFT;
            _mm_prefetch(&cp_occ[occ_id_pp_], _MM_HINT_T0);
        }
        i++;
        j++;
    }
        
    int lim = j, all_quit = 0;
    // Read a newly reached sample on the next round, after its prefetch.
    // The one-hot BWT bits select the symbol without data-dependent branches.
    // Keep LF and sample/sentinel semantics in sync with call_one_step above.
    while (all_quit < id)
    {
        for (int k=0; k<lim; k++)
        {
            if (offset[k] < 0) continue;
            int64_t pos = working_set[k];
            bool quit;
            int64_t sp = 0;
            if ((pos & SA_COMPX_MASK) == 0) {
                sp = sa_ms_byte[pos >> SA_COMPX];
                sp = sp << 32;
                sp = sp + sa_ls_word[pos >> SA_COMPX];
                sp += offset[k];
                quit = true;
            } else {
                const CP_OCC *cpl = &cp_occ[pos >> CP_SHIFT];
                const int64_t y = CP_BLOCK_SIZE - (pos & CP_MASK) - 1;
                const uint64_t t0 = (cpl->one_hot_bwt_str[0] >> y) & 1;
                const uint64_t t1 = (cpl->one_hot_bwt_str[1] >> y) & 1;
                const uint64_t t2 = (cpl->one_hot_bwt_str[2] >> y) & 1;
                const uint64_t t3 = (cpl->one_hot_bwt_str[3] >> y) & 1;
                if (__builtin_expect((t0 | t1 | t2 | t3) == 0, 0)) {
                    sp = 0; // Preserve call_one_step's sentinel result, regardless of offset.
                    quit = true;
                } else {
                    const int b = (int)(t1 + 2 * t2 + 3 * t3);
                    const uint64_t mm = cpl->one_hot_bwt_str[b] & one_hot_mask_array[pos & CP_MASK];
                    const int64_t nsp = this->count[b] + cpl->cp_count[b] + _mm_countbits_64(mm);
                    offset[k]++;
                    working_set[k] = nsp;
                    if ((nsp & SA_COMPX_MASK) == 0) {
                        _mm_prefetch(&sa_ms_byte[nsp >> SA_COMPX], _MM_HINT_T0);
                        _mm_prefetch(&sa_ls_word[nsp >> SA_COMPX], _MM_HINT_T0);
                    } else {
                        _mm_prefetch(&cp_occ[nsp >> CP_SHIFT], _MM_HINT_T0);
                    }
                    quit = false;
                }
            }
            if (quit) {
                coordArray[map_pos[k]] = sp;
                all_quit ++;
                if (i < id)
                {
                    pos = pos_ar[i];
                    working_set[k] = pos;
                    map_pos[k] = map_ar[i++];
                    offset[k] = 0;
                    if ((pos & SA_COMPX_MASK) == 0) {
                        _mm_prefetch(&sa_ms_byte[pos >> SA_COMPX], _MM_HINT_T0);
                        _mm_prefetch(&sa_ls_word[pos >> SA_COMPX], _MM_HINT_T0);
                    }
                    else {
                        _mm_prefetch(&cp_occ[pos >> CP_SHIFT], _MM_HINT_T0);
                    }
                }
                else
                    offset[k] = -1;
            }
        }
    }

    }

    for (size_t q = duplicate_begin; q < requested; ++q)
        coordArray[map_ar[q]] = coordArray[pos_ar[q]];
}
