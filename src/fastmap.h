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

Authors: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>;
         Heng Li <hli@jimmy.harvard.edu>
*****************************************************************************************/

#ifndef FASTMAP_HPP
#define FASTMAP_HPP

#include <ctype.h>
#include <zlib.h>
#include <stdio.h>
#include <unistd.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <ctype.h>
#include <math.h>
#include <fstream>
#include "bwa.h"
#include "bwamem.h"
#include "kthread.h"
#include "kvec.h"
#include "utils.h"
#include "bntseq.h"
#include "kseq.h"
#include "profiling.h"

KSEQ_DECLARE(gzFile)

#ifdef NUBWA_SRA
class ReadSource;
#endif
#ifdef BWAOPT_BAM
class BamOutput;
struct RunTrace;
#endif

typedef struct {
	kseq_t *ks, *ks2;
#ifdef NUBWA_SRA
	ReadSource *read_source;
#endif
	mem_opt_t *opt;
	mem_pestat_t *pes0;
	int64_t n_processed;
	int copy_comment;
	int64_t my_ntasks;
	int64_t ntasks;
	int64_t task_size;
	int64_t actual_chunk_size;
	FILE *fp;
	bool output_failed;
#ifdef BWAOPT_BAM
	BamOutput *bam;
	RunTrace *run_trace;
	bool bam_input_failed;
#endif
	uint8_t *ref_string; // owns the expanded index text
	FMI_search *fmi;	
} ktp_aux_t;

typedef struct {
	ktp_aux_t *aux;
	int n_seqs;
	bseq1_t *seqs;
	struct MemPoolJob *job;   // persistent pool job of this batch (pipelined I/O), or NULL
	int64_t seqs_capacity;    // pipelined I/O: allocated entries of seqs, for recycling
} ktp_data_t;

ktp_data_t *kt_pipeline(void *shared, int step, void *data, mem_opt_t *opt,
                        worker_t &w, teardown::ExpandedReference *final_reference_owner = nullptr);

    
void *kopen(const char *fn, int *_fd);
int kclose(void *a);
struct RunAlignment;
int main_mem(int argc, char *argv[], const RunAlignment *run = nullptr);

#endif
