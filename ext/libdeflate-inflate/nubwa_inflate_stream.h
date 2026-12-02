#ifndef NUBWA_INFLATE_STREAM_H
#define NUBWA_INFLATE_STREAM_H

#include <stddef.h>

/*
 * Control block for nubwa_inflate_stream_blocks().
 *
 * out[0..out_start) holds the history that precedes this call's output: the
 * last min(32768, bytes produced so far) bytes of the member. Decoding starts
 * bit_skip bits (0-7) into in[0], at the start of a block, and continues over
 * whole blocks until the final block ends or, after a non-final block, the
 * output position (counted from out[0]) reaches stop_out or in[0] advanced by
 * stop_in bytes.
 *
 * Outputs: out_len is the output position (from out[0]) after the last
 * decoded block. For a non-final stop, in_bitpos is the bit offset from in[0]
 * of the next block. For the final block, in_bitpos is 8 times the number of
 * input bytes the stream occupies (the next byte follows the stream).
 */
struct nubwa_inflate_stream {
	size_t out_start;
	size_t stop_out;
	size_t stop_in;
	unsigned bit_skip;
	size_t in_bitpos;
	size_t out_len;
	int is_final;
};

#endif
