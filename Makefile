##/*************************************************************************************
##                           The MIT License
##
##   BWA-MEM2  (Sequence alignment using Burrows-Wheeler Transform),
##   Copyright (C) 2019  Intel Corporation, Heng Li.
##
##   Permission is hereby granted, free of charge, to any person obtaining
##   a copy of this software and associated documentation files (the
##   "Software"), to deal in the Software without restriction, including
##   without limitation the rights to use, copy, modify, merge, publish,
##   distribute, sublicense, and/or sell copies of the Software, and to
##   permit persons to whom the Software is furnished to do so, subject to
##   the following conditions:
##
##   The above copyright notice and this permission notice shall be
##   included in all copies or substantial portions of the Software.
##
##   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
##   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
##   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
##   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
##   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
##   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
##   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
##   SOFTWARE.
##
##Contacts: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>;
##                                Heng Li <hli@jimmy.harvard.edu> 
##*****************************************************************************************/

.DEFAULT_GOAL := $(if $(arch),all,multi)

EXE ?= bwa-mem2
SAFE_DIR := ext/safestringlib
SAFE_STR_LIB := $(SAFE_DIR)/libsafestring.a
BWA_LIB := libbwa.a
INCLUDES := -Isrc -I$(SAFE_DIR)/include
PROJECT_CPPFLAGS := -DENABLE_PREFETCH -DV17=1 -DMATE_SORT=0 -DSAIS=1

ifneq ($(portable),)
STATIC_GCC := -static-libgcc -static-libstdc++
endif

ifeq ($(CXX),icpc)
CC = icc
endif

SSE_FLAGS := -msse -msse2 -msse3 -mssse3
ARCH_FLAGS_sse41 := $(SSE_FLAGS) -msse4.1
ARCH_FLAGS_sse42 := $(SSE_FLAGS) -msse4.1 -msse4.2
ARCH_FLAGS_avx := -mavx
ARCH_FLAGS_avx2 := -mavx2
ARCH_FLAGS_avx512 := -mavx512bw
ARCH_FLAGS_native := -march=native
ifeq ($(CXX),icpc)
ARCH_FLAGS_sse41 := -msse4.1
ARCH_FLAGS_sse42 := -msse4.2
ARCH_FLAGS_avx2 := -march=core-avx2
ARCH_FLAGS_avx512 := -xCORE-AVX512
endif
ARCH_FLAGS := $(if $(arch),$(or $(ARCH_FLAGS_$(arch)),$(arch)),$(ARCH_FLAGS_sse41))
CXXFLAGS += -std=c++17 -g -O3 -fpermissive $(ARCH_FLAGS)

OBJS=		src/fastmap.o src/bwtindex.o src/utils.o src/memcpy_bwamem.o src/kthread.o \
			src/kstring.o src/ksw.o src/bntseq.o src/bwamem.o src/profiling.o src/bandedSWA.o \
			src/FMI_search.o src/read_index_ele.o src/bwamem_pair.o src/kswv.o src/bwa.o \
			src/bwamem_extra.o src/kopen.o src/FMI_smem_batch.o src/pipeio.o
ifneq ($(filter 1,$(BWAOPT_TEXT_SA_INDEX) $(BWAOPT_NATIVE8)),)
PROJECT_CPPFLAGS += -DBWAOPT_TEXT_SA_INDEX
OBJS += src/paired_fm_index.o src/paired_fm_index_sidecar.o
endif
ifneq ($(filter 1,$(BWAOPT_REPEAT_PREFIX) $(BWAOPT_NATIVE8)),)
PROJECT_CPPFLAGS += -DBWAOPT_REPEAT_PREFIX
endif

# Run make clean when switching profiles or building a single different ISA.
ifeq ($(BWAOPT_NATIVE8),1)
BWAOPT_CIGAR_ANTIDIAGONAL ?= 1
PROJECT_CPPFLAGS += -DBWAOPT_PASS3_TABLE -DBWAOPT_FULL_SA_INDEX
OBJS += src/full_fm_index.o
src/fastmap.o: private PROJECT_CPPFLAGS += -DBWAOPT_FIRST_BWT_PILOT -DBWAOPT_REF0123_MMAP -DBWAOPT_CROSS_WITNESS_PILOT
src/kthread.o src/pipeio.o: private PROJECT_CPPFLAGS += -DBWAOPT_FIRST_BWT_PILOT
src/bwamem.o: private PROJECT_CPPFLAGS += -DBWAOPT_RETAINED_PURGE_PILOT -DBWAOPT_COMPACT_CHAIN_PILOT \
	-DBWAOPT_FIRST_BWT_PILOT -DBWAOPT_CROSS_WITNESS_PILOT
src/bandedSWA.o: private PROJECT_CPPFLAGS += -DBWAOPT_BSW_TAIL_PILOT -DBWAOPT_BSW_GEOMETRY_PILOT -DBWAOPT_BSW_ROW_ENDPOINTS_PILOT
src/FMI_search.o: private PROJECT_CPPFLAGS += -DBWAOPT_CROSS_WITNESS_PILOT
src/bwamem_pair.o: private PROJECT_CPPFLAGS += -DBWAOPT_PESTAT_HIST
src/kswv.o: private PROJECT_CPPFLAGS += -DBWAOPT_RESCUE_LAZY_QE -DBWAOPT_RESCUE_GAPFREE -DBWAOPT_RESCUE_QUERY_FAMILY
src/FMI_smem_batch.o: private PROJECT_CPPFLAGS += -DBWAOPT_FM_VPOPCNTDQ_PILOT -DBWAOPT_SHORT_PARENT_PILOT \
	-DBWAOPT_CROSS_WITNESS_PILOT -DBWAOPT_P2_PIVOT_PILOT
ifeq ($(arch),avx512)
src/bandedSWA.o: private PROJECT_CPPFLAGS += -DBWAOPT_BSW_ROW_RANGE_MASK -DBWAOPT_NATIVE8_GEOMETRY_PILOT
src/bwa.o src/pipeio.o: private PROJECT_CPPFLAGS += -DBWAOPT_P4_PACKED_RECORDS
endif
endif

ifeq ($(arch)-$(BWAOPT_CIGAR_ANTIDIAGONAL),avx512-1)
OBJS += src/cigar_antidiagonal.o
src/bwa.o: private PROJECT_CPPFLAGS += -DBWAOPT_CIGAR_BAND_PILOT -DBWAOPT_CIGAR_ANTIDIAGONAL_PILOT
else ifeq ($(BWAOPT_NATIVE8),1)
src/bwa.o: private PROJECT_CPPFLAGS += -DBWAOPT_CIGAR_BAND_PILOT
endif

.PHONY: all clean clean-objects multi sidecars check
all: $(EXE)

src/%.o: src/%.cpp
	$(CXX) -MMD -MP -c $(CXXFLAGS) $(PROJECT_CPPFLAGS) $(CPPFLAGS) $(INCLUDES) $< -o $@

multi: $(SAFE_STR_LIB)
	@set -e; for isa in sse41 sse42 avx avx2 avx512; do \
	    name=$$isa; if [ $$isa = avx512 ]; then name=avx512bw; fi; \
	    $(MAKE) clean-objects; \
	    $(MAKE) arch=$$isa EXE=bwa-mem2.$$name all; \
	done
	$(CXX) -Wall -O3 src/runsimd.cpp -I$(SAFE_DIR)/include $(SAFE_STR_LIB) $(STATIC_GCC) -o bwa-mem2

$(EXE): $(BWA_LIB) $(SAFE_STR_LIB) src/main.o
	$(CXX) $(CXXFLAGS) $(LDFLAGS) src/main.o $(BWA_LIB) -lpthread -lm -lz $(SAFE_STR_LIB) $(STATIC_GCC) -o $@

$(BWA_LIB): $(OBJS)
	rm -f $@
	$(AR) rcs $@ $(OBJS)

$(SAFE_STR_LIB):
	$(MAKE) -C $(SAFE_DIR) directories
	$(MAKE) -C $(SAFE_DIR) CC=$(CC) libsafestring.a

sidecars: tools/nubwa-full-index tools/nubwa-text-sa tools/nubwa-repeat-prefix

tools/nubwa-full-index: tools/full_index.cpp src/full_fm_index.cpp src/paired_fm_index.cpp src/paired_fm_index_sidecar.cpp \
    src/full_fm_index.h src/full_fm_index_inline.h src/paired_fm_index.h src/paired_fm_parallel.h src/FMI_search.h src/macro.h
	$(CXX) -std=c++17 -O3 -DSAIS=1 $(CPPFLAGS) $(INCLUDES) $(filter %.cpp,$^) -pthread -lz -o $@

tools/nubwa-text-sa: tools/text_sa.cpp src/paired_fm_index.cpp src/paired_fm_index_sidecar.cpp \
    src/paired_fm_index.h src/paired_fm_parallel.h src/FMI_search.h src/macro.h
	$(CXX) -std=c++17 -O3 -DSAIS=1 $(CPPFLAGS) $(INCLUDES) $(filter %.cpp,$^) -pthread -lz -o $@

tools/nubwa-repeat-prefix: tools/repeat_prefix.cpp src/repeat_prefix.h src/cross_witness_binding.h src/cross_witness_reference.h
	$(CXX) -std=c++17 -O3 $(CPPFLAGS) $(INCLUDES) $< -pthread -lz -o $@

check:
	python3 -B test/smoke.py $(EXE)

clean-objects:
	rm -f src/*.o src/*.d $(BWA_LIB)

clean: clean-objects
	rm -f $(EXE) bwa-mem2 bwa-mem2.sse41 bwa-mem2.sse42 bwa-mem2.avx bwa-mem2.avx2 bwa-mem2.avx512bw \
	    tools/nubwa-full-index tools/nubwa-text-sa tools/nubwa-repeat-prefix
	$(MAKE) -C $(SAFE_DIR) clean

-include $(OBJS:.o=.d) src/main.d
