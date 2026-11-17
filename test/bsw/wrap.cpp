// Thin C entry point around one build of BandedPairWiseSW (stock or new).
// Compiled twice by build.sh: once against the stock sources with
// -DBandedPairWiseSW=StockBSW -DWRAP_NAME=stock_run, once against src/.
#define private public   // test only: lets BSW_TEST_FILL reach the DP buffers
#include "bandedSWA.h"
#undef private
#include <string.h>
#include <stdlib.h>

#ifndef WRAP_NAME
#error WRAP_NAME must be defined
#endif

// par: o_del e_del o_ins e_ins zdrop end_bonus a b
extern "C" void WRAP_NAME(const int *par, int bits, int w, SeqPair *p, int n,
                          uint8_t *ref, uint8_t *qer)
{
    static thread_local BandedPairWiseSW *obj = NULL;
    static thread_local int key[8];
    static thread_local int8_t mat[25];
    if (obj == NULL || memcmp(key, par, sizeof(key)) != 0) {
        delete obj;
        memcpy(key, par, sizeof(key));
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) mat[i * 5 + j] = i == j ? par[6] : -par[7];
        for (int j = 0; j < 5; j++) mat[4 * 5 + j] = mat[j * 5 + 4] = -1;
        obj = new BandedPairWiseSW(par[0], par[1], par[2], par[3], par[4], par[5],
                                   mat, par[6], par[7], 1);
    }
    // BSW_TEST_FILL=<byte>: overwrite the persistent DP buffers before every
    // call, to expose reads of values left over from earlier calls.
    static const char *fill = getenv("BSW_TEST_FILL");
    if (fill) {
        int v = atoi(fill);
        memset(obj->F16_, v, MAX_SEQ_LEN16 * SIMD_WIDTH16 * 2);
        memset(obj->H16_, v, MAX_SEQ_LEN16 * SIMD_WIDTH16 * 2);
        memset(obj->H16__, v, MAX_SEQ_LEN16 * SIMD_WIDTH16 * 2);
        memset(obj->F8_, v, MAX_SEQ_LEN8 * SIMD_WIDTH8);
        memset(obj->H8_, v, MAX_SEQ_LEN8 * SIMD_WIDTH8);
        memset(obj->H8__, v, MAX_SEQ_LEN8 * SIMD_WIDTH8);
    }
    if (bits == 16) obj->getScores16(p, ref, qer, n, 1, w);
    else if (bits == 8) obj->getScores8(p, ref, qer, n, 1, w);
    else obj->scalarBandedSWAWrapper(p, ref, qer, n, 1, w);
}
