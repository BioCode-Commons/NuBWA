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

#define CAT2(a, b) a##b
#define CAT(a, b) CAT2(a, b)
static thread_local BandedPairWiseSW *last_obj = NULL;

#ifdef BWAOPT_BSW_TAIL_WRAP_TEST
extern "C" uint8_t *new_run_tail_buffer(int index) {
    uint8_t *buffers[] = {last_obj->soa1_, last_obj->soa2_, reinterpret_cast<uint8_t *>(last_obj->F16_),
                          reinterpret_cast<uint8_t *>(last_obj->H16_), reinterpret_cast<uint8_t *>(last_obj->H16__)};
    return buffers[index];
}
#endif

// The persistent DP buffers (F, H_h, H_v) of the last object used, so that the
// test can compare the complete state stock and new leave behind.
extern "C" size_t CAT(WRAP_NAME, _bufs)(int bits, const void **f, const void **h, const void **hv)
{
    if (last_obj == NULL) { *f = *h = *hv = NULL; return 0; }
    if (bits == 16) {
        *f = last_obj->F16_; *h = last_obj->H16_; *hv = last_obj->H16__;
        return (size_t)MAX_SEQ_LEN16 * SIMD_WIDTH16 * 2;
    }
    *f = last_obj->F8_; *h = last_obj->H8_; *hv = last_obj->H8__;
    return (size_t)MAX_SEQ_LEN8 * SIMD_WIDTH8;
}

static void fill_buffers(BandedPairWiseSW *obj, int v)
{
    memset(obj->F16_, v, MAX_SEQ_LEN16 * SIMD_WIDTH16 * 2);
    memset(obj->H16_, v, MAX_SEQ_LEN16 * SIMD_WIDTH16 * 2);
    memset(obj->H16__, v, MAX_SEQ_LEN16 * SIMD_WIDTH16 * 2);
    memset(obj->F8_, v, MAX_SEQ_LEN8 * SIMD_WIDTH8);
    memset(obj->H8_, v, MAX_SEQ_LEN8 * SIMD_WIDTH8);
    memset(obj->H8__, v, MAX_SEQ_LEN8 * SIMD_WIDTH8);
}

// par: o_del e_del o_ins e_ins zdrop end_bonus a b
// The DP buffers of a new object are filled with BSW_TEST_FILL (default 90),
// so that the stock and new objects start from identical states and then
// carry their state across groups and calls.  BSW_TEST_REFILL=1 refills them
// before every call.
extern "C" void WRAP_NAME(const int *par, int bits, int w, SeqPair *p, int n,
                          uint8_t *ref, uint8_t *qer)
{
    static thread_local BandedPairWiseSW *obj = NULL;
    static thread_local int key[8];
    static thread_local int8_t mat[25];
    static const int fill = getenv("BSW_TEST_FILL") ? atoi(getenv("BSW_TEST_FILL")) : 90;
    static const bool refill = getenv("BSW_TEST_REFILL") && atoi(getenv("BSW_TEST_REFILL"));
    if (obj == NULL || memcmp(key, par, sizeof(key)) != 0) {
        delete obj;
        memcpy(key, par, sizeof(key));
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) mat[i * 5 + j] = i == j ? par[6] : -par[7];
        for (int j = 0; j < 5; j++) mat[4 * 5 + j] = mat[j * 5 + 4] = -1;
        obj = new BandedPairWiseSW(par[0], par[1], par[2], par[3], par[4], par[5],
                                   mat, par[6], par[7], 1);
        fill_buffers(obj, fill);
    } else if (refill)
        fill_buffers(obj, fill);
    last_obj = obj;
    if (bits == 16) obj->getScores16(p, ref, qer, n, 1, w);
    else if (bits == 8) obj->getScores8(p, ref, qer, n, 1, w);
    else obj->scalarBandedSWAWrapper(p, ref, qer, n, 1, w);
}
