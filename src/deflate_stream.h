#ifndef NUBWA_DEFLATE_STREAM_H
#define NUBWA_DEFLATE_STREAM_H

#include <cstddef>
#include <cstdint>
#include <cstring>

#include <libdeflate.h>

#include "gzip_member.h"
#include "nubwa_inflate.h"

// Decodes one gzip member's DEFLATE stream in chunks of whole blocks, with
// the decoder that accepts exactly the streams zlib accepts.
//
// All state carried between chunks is what a single-shot decode carries
// between blocks: the bit position of the next block, the 32 KiB of output
// that distances may reach back to, and the decoder's cached static tables.
// A stream is accepted only if every block is decoded, the stream ends exactly
// where it ends, and `trailer_ok` agrees on the CRC-32 and size. Anything else,
// including a block that does not fit in the output buffer, is `error`, and
// the caller hands the input to zlib.
class DeflateStream {
public:
    static constexpr size_t window = 32768;

    enum class Status { more, final, error };

    explicit DeflateStream(nubwa_inflate_decompressor *decoder) : decoder(decoder) {}

    // Starts a member: empty history, no bits skipped.
    void begin()
    {
        history_size = 0;
        bit_skip = 0;
        crc = 0;
        total = 0;
    }

    // Input bytes that must be available (unless the file ends) for a call
    // with these limits to never meet a false end of input. A block decoded
    // after the stop checks produces at most `out_capacity` bytes and takes at
    // most two input bytes per output byte (15-bit literals), plus its header.
    static constexpr size_t input_needed(size_t out_capacity, size_t stop_in)
    {
        return stop_in + 2 * out_capacity + 4096;
    }

    // Decodes blocks from in[0..in_size), the byte at which the next block
    // starts (bit_skip bits in), into out[0..out_capacity). Stops after the
    // first block that ends at or past stop_out new output bytes or stop_in
    // input bytes. On more or final, data()/size() are the new bytes and
    // advance() the bytes to move the input by: for more, the byte holding the
    // next block's first bit (the next call continues inside it); for final,
    // the stream's length.
    Status decode(const unsigned char *in, size_t in_size, unsigned char *out, size_t out_capacity,
                  size_t stop_out, size_t stop_in)
    {
        std::memcpy(out, history, history_size);
        nubwa_inflate_stream st = {};
        st.out_start = history_size;
        st.stop_out = history_size + stop_out;
        st.stop_in = stop_in;
        st.bit_skip = bit_skip;
        if (in_size == 0 ||
            nubwa_inflate_stream_blocks(decoder, in, in_size, out, out_capacity, &st) != 0)
            return Status::error;
        data_ = out + history_size;
        size_ = st.out_len - history_size;
        advance_ = st.in_bitpos >> 3;
        bit_skip = unsigned(st.in_bitpos & 7);
        crc = libdeflate_crc32(crc, data_, size_);
        total += size_;
        const size_t keep = st.out_len < window ? st.out_len : window;
        std::memcpy(history, out + st.out_len - keep, keep);
        history_size = keep;
        return st.is_final ? Status::final : Status::more;
    }

    // The gzip trailer: CRC-32 and size modulo 2^32 of the whole member.
    bool trailer_ok(const unsigned char *trailer) const
    {
        return crc == gzip_little32(trailer) && uint32_t(total) == gzip_little32(trailer + 4);
    }

    const unsigned char *data() const { return data_; }
    size_t size() const { return size_; }
    size_t advance() const { return advance_; }

private:
    nubwa_inflate_decompressor *decoder;
    unsigned char history[window];
    size_t history_size = 0;
    unsigned bit_skip = 0;
    uint32_t crc = 0;
    uint64_t total = 0;
    const unsigned char *data_ = nullptr;
    size_t size_ = 0, advance_ = 0;
};

#endif
