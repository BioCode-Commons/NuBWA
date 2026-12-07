#ifndef NUBWA_INFLATE_H
#define NUBWA_INFLATE_H

#include <stddef.h>

#include "nubwa_inflate_stream.h"

/*
 * DEFLATE decompressor with zlib's acceptance rules; see
 * lib/deflate_decompress.c. The return value is 0 on success and nonzero for
 * any stream that zlib's inflate would not accept as a complete DEFLATE stream
 * of the given output size, or for output that does not fit.
 */
#ifdef __cplusplus
extern "C" {
#endif

struct nubwa_inflate_decompressor;

struct nubwa_inflate_decompressor *nubwa_inflate_alloc(void);
void nubwa_inflate_free(struct nubwa_inflate_decompressor *);
int nubwa_inflate_deflate_ex(struct nubwa_inflate_decompressor *,
                             const void *in, size_t in_nbytes,
                             void *out, size_t out_nbytes_avail,
                             size_t *actual_in_nbytes_ret,
                             size_t *actual_out_nbytes_ret);


/*
 * Decodes whole DEFLATE blocks from a block boundary, for streaming; see
 * nubwa_inflate_stream.h. Returns 0 on success (a stop at a block boundary or
 * the end of the stream) and nonzero for a stream zlib would reject or for a
 * block that does not fit in the output buffer. The input must extend at
 * least to the end of the last block decoded; bits taken from beyond the end of
 * the input are an error.
 */
int nubwa_inflate_stream_blocks(struct nubwa_inflate_decompressor *,
                                const void *in, size_t in_nbytes,
                                void *out, size_t out_nbytes_avail,
                                struct nubwa_inflate_stream *);

#ifdef __cplusplus
}
#endif

#endif
