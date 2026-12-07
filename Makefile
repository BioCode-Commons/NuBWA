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

# NuBWA build. Needs GNU Make, a C++17 compiler for x86-64 (tested with GCC 15) and zlib.
#
#   make                  SSE4.1, SSE4.2, AVX, AVX2 and AVX-512BW executables and the bwa-mem2 dispatcher
#                         that runs the best one the CPU supports
#   make arch=avx512      one executable, bwa-mem2, for one ISA (sse41, sse42, avx, avx2 or avx512)
#   make deps             report which dependencies were found and how to add the missing ones
#   make check            smoke tests (more in the check-* targets below)
#
# Optional features, each auto (the default: on when its library is found), 1 (required) or 0 (off):
#   WITH_JEMALLOC     link jemalloc                        ALLOCATOR_LIB=/path/libjemalloc.so.2
#   WITH_LIBDEFLATE   fast gzip/BGZF FASTQ input           LIBDEFLATE_ROOT=/prefix (include/, lib/libdeflate.a)
#   WITH_BAM          mem --bam and run (needs libdeflate)
#   WITH_SORT         integrated sorter and BAI for run    HTSLIB_CFLAGS=-I... HTSLIB_LIBS=/path/libhts.so
#                     (needs WITH_BAM; without it run pipes into samtools sort)
#   WITH_SRA          run --sra (ncbi-vdb)                 NCBI_VDB_ROOT=/prefix (include/, lib64/libncbi-vdb.a)
# Run make clean before switching ISA or features in the same checkout.

NUBWA_VERSION := 1.0.0

.DEFAULT_GOAL := $(if $(arch),all,multi)

# Goals that only report or tidy up still run when a dependency check would stop the build.
REPORT_ONLY := $(if $(MAKECMDGOALS),$(if $(filter-out deps clean clean-objects,$(MAKECMDGOALS)),,yes))
stop = $(if $(REPORT_ONLY),,$(error $(1)))

# NuBWA's kernels are x86-64 SIMD code (SSE4.1 to AVX-512BW). There is no ARM/Neon port.
TARGET_MACHINE := $(shell $(CXX) -dumpmachine 2>/dev/null)
ifeq ($(filter x86_64-% amd64-%,$(TARGET_MACHINE)),)
$(call stop,NuBWA builds for x86-64 only; $(CXX) targets '$(or $(TARGET_MACHINE),unknown)'. ARM and other architectures are not supported)
endif

EXE ?= bwa-mem2
# Check targets use the built executable; in the multi-ISA build that is the dispatcher.
CHECK_EXE := $(if $(arch),$(EXE))
SAFE_DIR := ext/safestringlib
SAFE_STR_LIB := $(SAFE_DIR)/libsafestring.a
BWA_LIB := libbwa.a
INCLUDES := -Isrc -I$(SAFE_DIR)/include
PROJECT_CPPFLAGS := -DENABLE_PREFETCH -DV17=1 -DMATE_SORT=0 -DSAIS=1 -DPACKAGE_VERSION='"$(NUBWA_VERSION)"'

ifneq ($(portable),)
STATIC_GCC := -static-libgcc -static-libstdc++
endif

# The flags of each ISA are stock BWA-MEM2's. Keep the default floating-point flags (no -march=native or
# -ffast-math): FMA contraction changes MAPQ and insert-size estimates, and with them the output.
SSE_FLAGS := -msse -msse2 -msse3 -mssse3
ARCH_FLAGS_sse41 := $(SSE_FLAGS) -msse4.1
ARCH_FLAGS_sse42 := $(SSE_FLAGS) -msse4.1 -msse4.2
ARCH_FLAGS_avx := -mavx
ARCH_FLAGS_avx2 := -mavx2
ARCH_FLAGS_avx512 := -mavx512bw
ifneq ($(arch),)
ifeq ($(ARCH_FLAGS_$(arch)),)
$(error Unknown arch=$(arch); use sse41, sse42, avx, avx2 or avx512, or no arch for the multi-ISA build)
endif
endif
ARCH_FLAGS := $(ARCH_FLAGS_$(or $(arch),sse41))
CXXFLAGS += -std=c++17 -g -O3 -fpermissive $(ARCH_FLAGS)

# --- Dependencies -----------------------------------------------------------------------------------------
# have_header HEADER [FLAGS]: nonempty when the C compiler finds HEADER. find_lib NAME...: the first library
# file the compiler finds in its search path, empty if none.
have_header = $(shell printf '\043include <%s>\n' '$(1)' | $(CC) $(2) -E -x c - >/dev/null 2>&1 && echo yes)
find_lib = $(firstword $(foreach f,$(1),$(filter /%,$(shell $(CC) -print-file-name=$(f) 2>/dev/null))))
# GCC 8 keeps std::filesystem in a separate library; later versions still ship it, and linking it is harmless.
STDCXXFS_LIB := $(if $(filter /%,$(shell $(CXX) -print-file-name=libstdc++fs.a 2>/dev/null)),-lstdc++fs)

WITH_JEMALLOC ?= auto
WITH_LIBDEFLATE ?= auto
WITH_BAM ?= auto
WITH_SORT ?= auto
WITH_SRA ?= auto
# feature NAME, FOUND, MESSAGE: resolves WITH_NAME to 1 or 0, and stops when it is 1 but FOUND is empty.
define feature
ifeq ($$(WITH_$(1)),auto)
override WITH_$(1) := $$(if $(2),1,0)
else ifeq ($$(WITH_$(1)),1)
ifeq ($(2),)
$$(call stop,WITH_$(1)=1: $(3). Run 'make deps' for details)
endif
else ifneq ($$(WITH_$(1)),0)
$$(error WITH_$(1) must be auto, 1 or 0, not '$$(WITH_$(1))')
endif
endef

ZLIB_FOUND := $(call have_header,zlib.h)
ifeq ($(ZLIB_FOUND),)
$(call stop,zlib development headers are missing (Debian/Ubuntu: apt install zlib1g-dev; Fedora: dnf install zlib-devel))
endif

ifneq ($(ALLOCATOR_LIB),)
JEMALLOC_FOUND := $(wildcard $(ALLOCATOR_LIB))
ifeq ($(JEMALLOC_FOUND),)
$(call stop,ALLOCATOR_LIB=$(ALLOCATOR_LIB) does not exist)
endif
else
ALLOCATOR_LIB := $(call find_lib,libjemalloc.so.2 libjemalloc.so)
JEMALLOC_FOUND := $(ALLOCATOR_LIB)
endif
JEMALLOC_HINT := jemalloc not found (apt install libjemalloc2, or set ALLOCATOR_LIB=/path/libjemalloc.so.2)
$(eval $(call feature,JEMALLOC,$(JEMALLOC_FOUND),$(JEMALLOC_HINT)))
ifeq ($(WITH_JEMALLOC),1)
ALLOCATOR_LINK := -Wl,--no-as-needed $(ALLOCATOR_LIB) -Wl,--as-needed
endif

LIBDEFLATE_ROOT ?= $(if $(wildcard ext/libdeflate/lib/libdeflate.a),ext/libdeflate)
ifneq ($(LIBDEFLATE_ROOT),)
LIBDEFLATE_CFLAGS ?= -I$(LIBDEFLATE_ROOT)/include
LIBDEFLATE_LIB ?= $(firstword $(wildcard $(LIBDEFLATE_ROOT)/lib/libdeflate.a $(LIBDEFLATE_ROOT)/lib64/libdeflate.a))
LIBDEFLATE_FOUND := $(and $(wildcard $(LIBDEFLATE_ROOT)/include/libdeflate.h),$(LIBDEFLATE_LIB))
else
LIBDEFLATE_LIB ?= $(call find_lib,libdeflate.a libdeflate.so)
LIBDEFLATE_FOUND := $(and $(call have_header,libdeflate.h),$(LIBDEFLATE_LIB))
endif
LIBDEFLATE_HINT := libdeflate not found (apt install libdeflate-dev, or set LIBDEFLATE_ROOT to a libdeflate install prefix)
$(eval $(call feature,LIBDEFLATE,$(LIBDEFLATE_FOUND),$(LIBDEFLATE_HINT)))
BAM_HINT := BAM output needs WITH_LIBDEFLATE: $(LIBDEFLATE_HINT)
$(eval $(call feature,BAM,$(filter 1,$(WITH_LIBDEFLATE)),$(BAM_HINT)))

ifeq ($(origin HTSLIB_LIBS),undefined)
ifneq ($(shell pkg-config --exists htslib 2>/dev/null && echo yes),)
HTSLIB_CFLAGS := $(shell pkg-config --cflags htslib)
HTSLIB_LIBS := $(shell pkg-config --libs htslib)
HTSLIB_FOUND := yes
else
HTSLIB_LIBS := $(call find_lib,libhts.so libhts.a)
HTSLIB_FOUND := $(and $(call have_header,htslib/sam.h,$(HTSLIB_CFLAGS)),$(HTSLIB_LIBS))
endif
else
HTSLIB_FOUND := $(call have_header,htslib/sam.h,$(HTSLIB_CFLAGS))
endif
SORT_HINT := the integrated sorter needs WITH_BAM and HTSlib (apt install libhts-dev, or set HTSLIB_CFLAGS and HTSLIB_LIBS)
$(eval $(call feature,SORT,$(and $(filter 1,$(WITH_BAM)),$(HTSLIB_FOUND)),$(SORT_HINT)))

NCBI_VDB_ROOT ?= /usr/local/ncbi/ncbi-vdb
NCBI_VDB_LIB ?= $(firstword $(wildcard $(NCBI_VDB_ROOT)/lib64/libncbi-vdb.a $(NCBI_VDB_ROOT)/lib/libncbi-vdb.a))
NCBI_WVDB_LIB ?= $(firstword $(wildcard $(NCBI_VDB_ROOT)/lib64/libncbi-wvdb.a $(NCBI_VDB_ROOT)/lib/libncbi-wvdb.a))
SRA_FOUND := $(and $(wildcard $(NCBI_VDB_ROOT)/include/vdb/manager.h),$(NCBI_VDB_LIB))
SRA_HINT := ncbi-vdb not found under NCBI_VDB_ROOT=$(NCBI_VDB_ROOT) (build ncbi-vdb and set NCBI_VDB_ROOT to its install prefix)
$(eval $(call feature,SRA,$(SRA_FOUND),$(SRA_HINT)))

onoff = $(if $(filter 1,$(1)),on,off)
ifeq ($(MAKELEVEL),0)
ifeq ($(filter clean clean-objects deps,$(MAKECMDGOALS)),)
$(info NuBWA $(NUBWA_VERSION): arch=$(or $(arch),multi-ISA) jemalloc=$(call onoff,$(WITH_JEMALLOC)) \
    libdeflate=$(call onoff,$(WITH_LIBDEFLATE)) bam=$(call onoff,$(WITH_BAM)) sort=$(call onoff,$(WITH_SORT)) \
    sra=$(call onoff,$(WITH_SRA)) ('make deps' explains))
endif
endif

# --- Objects ----------------------------------------------------------------------------------------------
OBJS=		src/fastmap.o src/bwtindex.o src/utils.o src/memcpy_bwamem.o src/kthread.o \
			src/kstring.o src/ksw.o src/bntseq.o src/bwamem.o src/profiling.o src/bandedSWA.o \
			src/FMI_search.o src/read_index_ele.o src/bwamem_pair.o src/kswv.o src/bwa.o \
			src/bwamem_extra.o src/kopen.o src/FMI_smem_batch.o src/pipeio.o src/output_gate.o src/mempool.o \
			src/paired_fm_index.o src/paired_fm_index_sidecar.o src/packed_locate.o src/full_fm_index.o

ifneq ($(filter 1,$(WITH_LIBDEFLATE) $(WITH_BAM)),)
INCLUDES += $(LIBDEFLATE_CFLAGS)
LINK_LIBDEFLATE := $(LIBDEFLATE_LIB)
endif
ifeq ($(WITH_LIBDEFLATE),1)
INFLATE_DIR := ext/libdeflate-inflate
INCLUDES += -I$(INFLATE_DIR)
INFLATE_OBJS := $(INFLATE_DIR)/lib/deflate_decompress.o $(INFLATE_DIR)/lib/x86/cpu_features.o
src/pipeio.o: private PROJECT_CPPFLAGS += -DBWAOPT_FAST_INPUT
OBJS += src/fastq_input.o $(INFLATE_OBJS)

$(INFLATE_OBJS): %.o: %.c
	$(CC) -MMD -MP -std=gnu11 -O3 -Wall -Wno-unused-function $(CPPFLAGS) -I$(INFLATE_DIR) -c $< -o $@

test/inflate-diff: test/inflate_diff.cpp $(INFLATE_OBJS)
	$(CXX) -std=c++17 -O2 -g $(CPPFLAGS) -Isrc -I$(INFLATE_DIR) $(LIBDEFLATE_CFLAGS) $(LDFLAGS) \
	    test/inflate_diff.cpp $(INFLATE_OBJS) $(LIBDEFLATE_LIB) -lz -pthread -o $@

check-inflate: test/inflate-diff
	test/inflate-diff --cases 300000 --threads 1 --seed 1
endif

ifeq ($(WITH_SRA),1)
PROJECT_CPPFLAGS += -DNUBWA_SRA
src/sra_reader.o: private INCLUDES += -I$(NCBI_VDB_ROOT)/include
OBJS += src/sra_reader.o
SRA_LIB := $(NCBI_VDB_LIB)
SRA_LDLIBS := $(NCBI_VDB_LIB) -ldl

.PHONY: check-sra-decode check-sra-regress
check-sra-decode: test/sra-decode

test/sra-decode: test/sra_decode.cpp src/sra_reader.o $(NCBI_VDB_LIB)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(LDFLAGS) $^ -ldl -pthread -lm -o $@

check-sra-regress: $(CHECK_EXE) test/sra-decode test/sra-fixture test/sra-fail-close.so \
    ext/LICENSE.ncbi-vdb ext/LICENSE.ncbi-vdb.bzip2 ext/LICENSE.ncbi-vdb.mbedtls \
    ext/LICENSE.ncbi-vdb.zlib ext/LICENSE.ncbi-vdb.zstd
	python3 -B test/sra_regress.py $(EXE) test/sra-decode test/sra-fixture test/sra-fail-close.so

test/sra-fixture: test/sra_fixture.cpp $(NCBI_WVDB_LIB)
	$(CXX) -std=c++17 -O2 -I$(NCBI_VDB_ROOT)/include $^ -ldl -pthread -lm -o $@

test/sra-fail-close.so: test/fail_close.c
	$(CC) -Wall -shared -fPIC $< -ldl -o $@
endif

ifeq ($(WITH_BAM),1)
PROJECT_CPPFLAGS += -DBWAOPT_BAM
OBJS += src/bam_encode.o src/bgzf_writer.o src/run.o
ifeq ($(WITH_SORT),1)
PROJECT_CPPFLAGS += -DBWAOPT_BAM_SORT
src/bam_sort.o src/bam_bai.o: private INCLUDES += $(HTSLIB_CFLAGS)
OBJS += src/bam_sort.o src/bam_bai.o
SORT_LDLIBS := $(HTSLIB_LIBS)
SORT_CHECK := test/bam-sort-fixture

test/bam-sort-fixture: test/bam_sort_fixture.cpp src/bam_sort.o src/bam_bai.o src/bgzf_writer.o $(LIBDEFLATE_LIB)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(HTSLIB_CFLAGS) $(LDFLAGS) $^ $(SORT_LDLIBS) -Wl,--wrap=mmap -Wl,--wrap=munmap -pthread -o $@
endif

.PHONY: check-bam
check-bam: $(CHECK_EXE) test/bam-long-cigar test/bam-fail-close.so ext/LICENSE.libdeflate $(SORT_CHECK)
	NUBWA_TEST_CLOSE_SHIM="$(abspath test/bam-fail-close.so)" python3 -B test/bam_regress.py $(EXE)
	python3 -B test/bam_long_cigar.py test/bam-long-cigar
ifeq ($(WITH_SORT),1)
	python3 -B test/bam_sort_regress.py $(SORT_CHECK)
	bash test/sort_budget_cgroup_test.sh $(EXE)
endif

test/bam-long-cigar: test/bam_long_cigar.cpp $(BWA_LIB) $(SAFE_STR_LIB) $(LIBDEFLATE_LIB)
	$(CXX) $(CXXFLAGS) $(PROJECT_CPPFLAGS) $(CPPFLAGS) $(INCLUDES) $(LDFLAGS) $^ $(SORT_LDLIBS) -pthread -lm -lz -ldl \
	    $(STDCXXFS_LIB) -o $@

test/bam-fail-close.so: test/fail_close.c
	$(CC) -Wall -shared -fPIC $< -ldl -o $@

ifeq ($(WITH_SORT)-$(WITH_SRA),1-1)
.PHONY: check-pipeline-failures
check-pipeline-failures: $(CHECK_EXE) test/bam-sort-fixture test/sra-fixture test/pipeline-faults.so
	python3 -B test/pipeline_failure_regress.py $(EXE) test/bam-sort-fixture test/sra-fixture test/pipeline-faults.so

test/pipeline-faults.so: test/pipeline_faults.c
	$(CC) -Wall -shared -fPIC $< -ldl -o $@
endif
endif

# Every executable has the full set of optimizations. Where a kernel needs a wider ISA than the target, the
# source falls back to the stock kernel. The full-index sources are shared with the sidecar builders in
# tools/, which leave these three out.
PROJECT_CPPFLAGS += -DBWAOPT_TEXT_SA_INDEX -DBWAOPT_REPEAT_PREFIX -DBWAOPT_PASS3_TABLE
ifeq ($(arch),avx512)
# AVX-512BW only: the banded-extension row masks, the native 8-bit geometry, vector lane compaction, packed
# FASTQ records and the anti-diagonal CIGAR kernel.
OBJS += src/cigar_antidiagonal.o
src/bandedSWA.o: private PROJECT_CPPFLAGS += -DBWAOPT_BSW_ROW_RANGE_MASK -DBWAOPT_NATIVE8_GEOMETRY -DBWAOPT_BSW_COMPACT_UNGAPPED_VECTOR
src/bwa.o: private PROJECT_CPPFLAGS += -DBWAOPT_PACKED_RECORDS -DBWAOPT_CIGAR_ANTIDIAGONAL
src/pipeio.o: private PROJECT_CPPFLAGS += -DBWAOPT_PACKED_RECORDS
endif

.PHONY: all clean clean-objects multi sidecars exact-table deps check check-sidecars check-inflate check-fastq-fast
all: $(EXE)

src/%.o: src/%.cpp
	$(CXX) -MMD -MP -c $(CXXFLAGS) $(PROJECT_CPPFLAGS) $(CPPFLAGS) $(INCLUDES) $< -o $@

# The widest instruction set first: the objects and libbwa.a left in the tree, which the test fixtures link,
# are then SSE4.1's and run on any x86-64 CPU NuBWA supports.
multi: $(SAFE_STR_LIB)
	@set -e; for isa in avx512 avx2 avx sse42 sse41; do \
	    name=$$isa; if [ $$isa = avx512 ]; then name=avx512bw; fi; \
	    $(MAKE) clean-objects; \
	    $(MAKE) arch=$$isa EXE=bwa-mem2.$$name all; \
	done
	$(CXX) -Wall -O3 src/runsimd.cpp -I$(SAFE_DIR)/include $(SAFE_STR_LIB) $(STATIC_GCC) -o bwa-mem2

$(EXE): $(BWA_LIB) $(SAFE_STR_LIB) src/main.o $(LINK_LIBDEFLATE) $(SRA_LIB)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) src/main.o $(BWA_LIB) $(ALLOCATOR_LINK) $(SRA_LDLIBS) $(SORT_LDLIBS) $(LINK_LIBDEFLATE) \
	    -lpthread -lm -lz -ldl $(SAFE_STR_LIB) $(STDCXXFS_LIB) $(STATIC_GCC) -o $@

$(BWA_LIB): $(OBJS)
	rm -f $@
	$(AR) rcs $@ $(OBJS)

$(SAFE_STR_LIB):
	$(MAKE) -C $(SAFE_DIR) directories
	$(MAKE) -C $(SAFE_DIR) CC=$(CC) libsafestring.a

test/fastq-fast-diff: test/fastq_fast_diff.cpp src/fastq_fast.h src/kseq.h src/memcpy_bwamem.cpp $(SAFE_STR_LIB)
	$(CXX) -std=c++17 -O2 -g -fpermissive -Wno-write-strings $(CPPFLAGS) $(INCLUDES) \
	    test/fastq_fast_diff.cpp src/memcpy_bwamem.cpp $(SAFE_STR_LIB) -o $@

check-fastq-fast: test/fastq-fast-diff
	test/fastq-fast-diff 20000 1

# --- Reference sidecars and offline builders --------------------------------------------------------------
sidecars: tools/nubwa-text-sa tools/nubwa-repeat-prefix tools/nubwa-fm-core tools/nubwa-warm

exact-table: tools/exact_table/exact_table

FULL_INDEX_SOURCES := src/full_fm_index.cpp src/paired_fm_index.cpp src/paired_fm_index_sidecar.cpp
FULL_INDEX_HEADERS := src/full_fm_index.h src/full_fm_index_inline.h src/paired_fm_index.h src/cpu_test.h \
	src/paired_fm_parallel.h src/FMI_search.h src/macro.h src/index_binding.h

tools/nubwa-full-index: tools/full_index.cpp $(FULL_INDEX_SOURCES) $(FULL_INDEX_HEADERS)
	$(CXX) -std=c++17 -O3 -DSAIS=1 $(CPPFLAGS) $(INCLUDES) $(filter %.cpp,$^) -pthread -lz -ldl -o $@

tools/nubwa-full-index-retable: $(FULL_INDEX_SOURCES) $(FULL_INDEX_HEADERS) tools/full_index_retable.inc
	$(CXX) -std=c++17 -O3 -DSAIS=1 -DNUBWA_FULL_INDEX_RETABLE $(CPPFLAGS) $(INCLUDES) \
	    $(filter %.cpp,$^) -pthread -lz -ldl -o $@

tools/nubwa-text-sa: tools/text_sa.cpp src/paired_fm_index.cpp src/paired_fm_index_sidecar.cpp \
    src/paired_fm_index.h src/paired_fm_parallel.h src/FMI_search.h src/macro.h src/index_binding.h
	$(CXX) -std=c++17 -O3 -DSAIS=1 $(CPPFLAGS) $(INCLUDES) $(filter %.cpp,$^) -pthread -lz -ldl -o $@

tools/nubwa-repeat-prefix: tools/repeat_prefix.cpp src/repeat_prefix.h src/cross_witness_binding.h src/cross_witness_reference.h \
    src/index_binding.h src/publish_file.h src/sys_compat.h
	$(CXX) -std=c++17 -O3 $(CPPFLAGS) $(INCLUDES) $< -pthread -lz -ldl $(STDCXXFS_LIB) -o $@

tools/nubwa-fm-core: tools/fm_core.cpp src/fm_core.h src/index_memory.h src/pac_binding.h src/pac_decode.h \
    src/cpu_test.h src/index_binding.h src/publish_file.h src/sys_compat.h
	$(CXX) -std=c++17 -O3 $(CPPFLAGS) $(INCLUDES) $< -pthread -lz -ldl -o $@

tools/nubwa-warm: tools/warm.cpp src/index_memory.h
	$(CXX) -std=c++17 -O3 $(CPPFLAGS) $(INCLUDES) $< -pthread -o $@

tools/exact_table/exact_table: tools/exact_table/exact_table.cpp src/exact_table_build.h src/exact_minindex.h
	$(CXX) -std=c++17 -O2 $(CPPFLAGS) $< -o $@

# --- Checks -----------------------------------------------------------------------------------------------
check:
	python3 -B test/smoke.py $(EXE)
	bash test/launcher_memory_test.sh
	bash test/dispatch_test.sh
ifeq ($(WITH_LIBDEFLATE),1)
	$(MAKE) check-inflate
endif
	$(MAKE) check-fastq-fast

test/pac-decode-test: test/pac_decode_test.cpp src/pac_decode.h src/cpu_test.h
	$(CXX) -std=c++17 -O2 -Isrc $< -o $@

check-sidecars: sidecars exact-table tools/nubwa-full-index test/pac-decode-test
	test/pac-decode-test
	python3 -B test/smoke.py $(EXE) --sidecars
	python3 -B test/fm_core_regress.py $(EXE)
	python3 -B test/index_binding_regress.py $(EXE)
	python3 -B test/publish_regress.py $(EXE)

found = $(if $(1),found   $(1),MISSING)
deps:
	@echo "NuBWA $(NUBWA_VERSION) build dependencies ($(CXX), target $(TARGET_MACHINE)):"
	@echo "  zlib        required          $(if $(ZLIB_FOUND),found,MISSING (apt install zlib1g-dev))"
	@echo "  jemalloc    WITH_JEMALLOC=$(WITH_JEMALLOC)   $(call found,$(JEMALLOC_FOUND))"
	@echo "  libdeflate  WITH_LIBDEFLATE=$(WITH_LIBDEFLATE) $(call found,$(LIBDEFLATE_FOUND))"
	@echo "  BAM output  WITH_BAM=$(WITH_BAM)        (needs libdeflate)"
	@echo "  HTSlib      WITH_SORT=$(WITH_SORT)       $(call found,$(and $(HTSLIB_FOUND),$(HTSLIB_LIBS)))"
	@echo "  ncbi-vdb    WITH_SRA=$(WITH_SRA)        $(call found,$(and $(SRA_FOUND),$(NCBI_VDB_ROOT)))"
	@echo "Missing optional libraries only turn their feature off. To add them:"
	@echo "  jemalloc    apt install libjemalloc2 (or ALLOCATOR_LIB=/path/libjemalloc.so.2)"
	@echo "  libdeflate  apt install libdeflate-dev (or LIBDEFLATE_ROOT=/prefix with include/ and lib/libdeflate.a)"
	@echo "  HTSlib      apt install libhts-dev (or HTSLIB_CFLAGS=-I/prefix/include HTSLIB_LIBS=/path/libhts.so)"
	@echo "  ncbi-vdb    build github.com/ncbi/ncbi-vdb and set NCBI_VDB_ROOT=/prefix"
	@echo "The tests also need Python 3.9 or newer and samtools."

clean-objects:
	rm -f src/*.o src/*.d ext/libdeflate-inflate/lib/*.[od] ext/libdeflate-inflate/lib/x86/*.[od] $(BWA_LIB)

clean: clean-objects
	rm -f $(EXE) bwa-mem2 bwa-mem2.sse41 bwa-mem2.sse42 bwa-mem2.avx bwa-mem2.avx2 bwa-mem2.avx512bw \
	    tools/nubwa-text-sa tools/nubwa-repeat-prefix tools/nubwa-fm-core tools/nubwa-warm \
	    tools/nubwa-full-index tools/nubwa-full-index-retable \
	    tools/exact_table/exact_table test/sra-decode test/inflate-diff test/fastq-fast-diff \
	    test/bam-long-cigar test/bam-sort-fixture test/bam-fail-close.so test/sra-fixture test/sra-fail-close.so \
	    test/pipeline-faults.so test/pac-decode-test
	$(MAKE) -C $(SAFE_DIR) clean

-include $(OBJS:.o=.d) src/main.d
