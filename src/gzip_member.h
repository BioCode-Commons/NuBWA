#ifndef NUBWA_GZIP_MEMBER_H
#define NUBWA_GZIP_MEMBER_H

#include <cstddef>
#include <cstdint>

#include <libdeflate.h>

inline unsigned gzip_little16(const unsigned char *p)
{
    return unsigned(p[0]) | (unsigned(p[1]) << 8);
}

inline uint32_t gzip_little32(const unsigned char *p)
{
    return gzip_little16(p) | (uint32_t(gzip_little16(p + 2)) << 16);
}

// Decodes one complete gzip member whose header occupies `header` bytes.
// `raw(in, in_size, out, out_size, &used, &produced)` inflates a DEFLATE
// stream and returns false for anything but a complete stream. The member is
// accepted only if the DEFLATE stream ends exactly at the trailer, fills
// `output_size` bytes and matches the CRC-32 and size in the trailer.
template <class Raw>
bool gzip_member_decode(Raw &&raw, const unsigned char *input, size_t input_size, size_t header,
                        unsigned char *output, size_t output_size)
{
    if (input_size < header + 2 + 8) return false;
    const size_t deflate_size = input_size - header - 8;
    size_t used, produced;
    if (!raw(input + header, deflate_size, output, output_size, &used, &produced) ||
        used != deflate_size || produced != output_size)
        return false;
    const unsigned char *trailer = input + input_size - 8;
    return libdeflate_crc32(0, output, produced) == gzip_little32(trailer) &&
           uint32_t(produced) == gzip_little32(trailer + 4);
}

#endif
