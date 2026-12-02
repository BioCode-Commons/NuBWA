/*
 * Gives this copy of libdeflate's decompressor its own link-time names, so it
 * can be linked together with the unmodified libdeflate library.
 */
#ifndef NUBWA_INFLATE_RENAME_H
#define NUBWA_INFLATE_RENAME_H

#define libdeflate_alloc_decompressor		nubwa_inflate_alloc
#define libdeflate_alloc_decompressor_ex	nubwa_inflate_alloc_ex
#define libdeflate_free_decompressor		nubwa_inflate_free
#define libdeflate_deflate_decompress		nubwa_inflate_deflate
#define libdeflate_deflate_decompress_ex	nubwa_inflate_deflate_ex
#define libdeflate_default_malloc_func		nubwa_inflate_default_malloc_func
#define libdeflate_default_free_func		nubwa_inflate_default_free_func
#define libdeflate_x86_cpu_features		nubwa_inflate_x86_cpu_features
#define libdeflate_init_x86_cpu_features	nubwa_inflate_init_x86_cpu_features
#define libdeflate_aligned_malloc		nubwa_inflate_aligned_malloc
#define libdeflate_aligned_free			nubwa_inflate_aligned_free

#endif
