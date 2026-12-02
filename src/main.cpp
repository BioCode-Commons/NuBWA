/*************************************************************************************
                           The MIT License

   BWA-MEM2  (Sequence alignment using Burrows-Wheeler Transform),
   Copyright (C) 2019 Intel Corporation, Heng Li.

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

Contacts: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>;
                                Heng Li <hli@jimmy.harvard.edu> 
*****************************************************************************************/

// ----------------------------------
#include <chrono>
#include "main.h"
#ifdef BWAOPT_BAM
#include "run.h"
#endif

// The Makefile passes the version; this default covers other builds.
#ifndef PACKAGE_VERSION
#define PACKAGE_VERSION "1.0.0"
#endif
// The upstream release NuBWA is based on (upstream commit 97978f9, one commit after the v2.3 tag;
// upstream v2.3 itself still reports version 2.2.1).
#define UPSTREAM_VERSION "BWA-MEM2 2.3"


// ----------------------------------
uint64_t prof[LIM_R];
tprof_row tprof[LIM_R];
// ----------------------------------

int usage()
{
    fprintf(stderr, "NuBWA %s (based on %s)\n", PACKAGE_VERSION, UPSTREAM_VERSION);
    fprintf(stderr, "Usage: bwa-mem2 <command> <arguments>\n");
    fprintf(stderr, "Commands:\n");
    fprintf(stderr, "  index         create index\n");
    fprintf(stderr, "  mem           alignment\n");
#ifdef BWAOPT_BAM
    fprintf(stderr, "  run           align reads and write indexed coordinate-sorted BAM\n");
#endif
    fprintf(stderr, "  version       print version number\n");
    return 1;
}

int main(int argc, char* argv[])
{
    int ret = -1;
    if (argc < 2) return usage();

    if (strcmp(argv[1], "index") == 0)
    {
         const auto start = std::chrono::steady_clock::now();
         ret = bwa_index(argc-1, argv+1);
         const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
         fprintf(stderr, "Total time taken: %0.4lf\n", elapsed.count());
         return ret;
    }
    else if (strcmp(argv[1], "mem") == 0 || strcmp(argv[1], "run") == 0)
    {
        const bool run = strcmp(argv[1], "run") == 0;
#ifndef BWAOPT_BAM
        if (run) {
            fprintf(stderr, "nubwa run requires a build with BAM output (WITH_BAM=1, which needs libdeflate)\n");
            return 1;
        }
#endif
        kstring_t pg = {0,0,0};
        extern char *bwa_pg;

        fprintf(stderr, "-----------------------------\n");
#if __AVX512BW__
        fprintf(stderr, "Executing in AVX512 mode!!\n");
#elif __AVX2__
        fprintf(stderr, "Executing in AVX2 mode!!\n");
#elif __AVX__
        fprintf(stderr, "Executing in AVX mode!!\n");        
#elif __SSE4_2__
        fprintf(stderr, "Executing in SSE4.2 mode!!\n");
#elif __SSE4_1__
        fprintf(stderr, "Executing in SSE4.1 mode!!\n");        
#endif
        fprintf(stderr, "-----------------------------\n");

        #if SA_COMPRESSION
        fprintf(stderr, "* SA compression enabled with xfactor: %d\n", 0x1 << SA_COMPX);
        #endif
        
        ksprintf(&pg, "@PG\tID:bwa-mem2\tPN:bwa-mem2\tVN:%s\tCL:%s", PACKAGE_VERSION, argv[0]);

        for (int i = 1; i < argc; ++i) ksprintf(&pg, " %s", argv[i]);
        ksprintf(&pg, "\n");
        bwa_pg = pg.s;
#ifdef BWAOPT_BAM
        if (run) ret = main_run(argc-1, argv+1);
        else
#endif
            ret = main_mem(argc-1, argv+1);
        free(bwa_pg);
        
        /** Enable this return to avoid printing of the runtime profiling **/
        //return ret;
    }
    else if (strcmp(argv[1], "version") == 0)
    {
        puts(PACKAGE_VERSION);
        return 0;
    } else {
        fprintf(stderr, "ERROR: unknown command '%s'\n", argv[1]);
        return 1;
    }

    if (ret == 0) {
        fprintf(stderr, "\nImportant parameter settings: \n");
        fprintf(stderr, "\tBATCH_SIZE: %d\n", BATCH_SIZE);
        fprintf(stderr, "\tMAX_SEQ_LEN_REF: %d\n", MAX_SEQ_LEN_REF);
        fprintf(stderr, "\tMAX_SEQ_LEN_QER: %d\n", MAX_SEQ_LEN_QER);
        fprintf(stderr, "\tMAX_SEQ_LEN8: %d\n", MAX_SEQ_LEN8);
        fprintf(stderr, "\tSEEDS_PER_READ: %d\n", SEEDS_PER_READ);
        fprintf(stderr, "\tSIMD_WIDTH8 X: %d\n", SIMD_WIDTH8);
        fprintf(stderr, "\tSIMD_WIDTH16 X: %d\n", SIMD_WIDTH16);
        fprintf(stderr, "\tAVG_SEEDS_PER_READ: %d\n", AVG_SEEDS_PER_READ);
    }
    
    return ret;
}
