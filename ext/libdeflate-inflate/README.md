# DEFLATE decompressor with zlib's acceptance rules

This directory holds a copy of the decompressor from libdeflate 1.26
(https://github.com/ebiggers/libdeflate, MIT license, see `../LICENSE.libdeflate`),
modified so that it rejects every DEFLATE stream that zlib's `inflate` rejects.
The list of changes is at the top of `lib/deflate_decompress.c`. Unmodified
upstream files: `common_defs.h`, `libdeflate.h`, `lib/lib_common.h`,
`lib/deflate_constants.h`, `lib/cpu_features_common.h`, `lib/x86/cpu_features.h`,
`lib/x86/decompress_impl.h`. Upstream files with edits: `lib/deflate_decompress.c`,
`lib/decompress_template.h`, `lib/x86/cpu_features.c`.

The decompressor can also stop after a block and resume from the next block
boundary (`nubwa_inflate_stream_blocks`, `nubwa_inflate_stream.h`), so that a
gzip member of any size is decoded in chunks. A resumed call carries only what
a single call carries from block to block: the position of the next block, the
last 32 KiB of output and the cached static tables. `src/deflate_stream.h` is
the driver and `test/inflate_diff.cpp` compares it with zlib. The changes are
the `st` argument of `lib/decompress_template.h` and the entry point at the end
of the dispatch section in `lib/deflate_decompress.c`.

`nubwa_rename.h` renames the exported symbols so that the object links beside the
stock library, which is still used for CRC-32. `nubwa_inflate.h` declares the
interface. `test/inflate_diff.cpp` is the differential test against zlib.
