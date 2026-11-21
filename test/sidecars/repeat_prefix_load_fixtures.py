#!/usr/bin/env python3
import struct
import sys
import zlib
from pathlib import Path

source, output = map(Path, sys.argv[1:])
data = source.read_bytes()
rows = struct.unpack_from('<Q', data, 24)[0]
header_bytes = 120
directory = header_bytes + ((2 * rows + 63) // 64) * 8
samples = (rows + 63) // 64


def mark(sample, payload=data):
    return 128 * sample + payload[directory + sample]


def present(bit, payload=data):
    return payload[header_bytes + bit // 8] & (1 << (bit % 8))


def save(name, damaged, valid_crc=True):
    if valid_crc:
        struct.pack_into('<Q', damaged, 112, zlib.crc32(damaged[header_bytes:]))
    output.with_name(output.name + f'.{name}').write_bytes(damaged)


bad = bytearray(data)
bad[directory + (rows - 2) // 64] = 255
save('bounds', bad)

sample = samples // 2
first = mark(sample)
candidate = next(bit for bit in range(first + 1, 128 * sample + 256) if present(bit))
bad = bytearray(data)
bad[directory + sample] = candidate - 128 * sample
save('rank', bad)

bad = bytearray(data)
bad[-1] ^= 1
save('crc', bad, valid_crc=False)
save('truncated', bytearray(data[:-1]), valid_crc=False)

if len(data) > (8 << 20):
    for worker in range(1, 4):
        seam = worker * samples // 4
        # Preserve the right range's first anchor and everything after it.
        # Only its predecessor can detect the missing mark before the seam.
        lost = next(bit for bit in range(mark(seam - 1) + 1, mark(seam)) if present(bit))
        bad = bytearray(data)
        bad[header_bytes + lost // 8] ^= 1 << (lost % 8)
        save(f'seam{worker}', bad)
