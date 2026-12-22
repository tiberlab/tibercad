/* Workaround for CUDA 11.x with recent glibc headers (>= 2.34 / 2.41):
 *  - glibc uses __attribute__((__malloc__(dealloc,n))), unknown to nvcc's front end
 *  - glibc 2.41 declares C23 sinpi/cospi with noexcept, clashing with CUDA's decls
 * Must be seen before cuda_runtime.h (see cuda_runtime.h wrapper in same dir).
 * Used via CUDA_COMPAT_FLAGS in Make.cuda. */
#ifndef GLIBC_CUDA_COMPAT_H
#define GLIBC_CUDA_COMPAT_H
#include <sys/cdefs.h>
#undef  __attr_dealloc
#define __attr_dealloc(dealloc, argno)
#undef  __attr_dealloc_free
#define __attr_dealloc_free

/* hide glibc's sinpi/cospi declarations under another name */
#define sinpi __glibc_sinpi
#define cospi __glibc_cospi
#define __DECL_SIMD___glibc_sinpi
#define __DECL_SIMD___glibc_sinpif
#define __DECL_SIMD___glibc_sinpil
#define __DECL_SIMD___glibc_sinpif16
#define __DECL_SIMD___glibc_sinpif32
#define __DECL_SIMD___glibc_sinpif64
#define __DECL_SIMD___glibc_sinpif128
#define __DECL_SIMD___glibc_sinpif32x
#define __DECL_SIMD___glibc_sinpif64x
#define __DECL_SIMD___glibc_cospi
#define __DECL_SIMD___glibc_cospif
#define __DECL_SIMD___glibc_cospil
#define __DECL_SIMD___glibc_cospif16
#define __DECL_SIMD___glibc_cospif32
#define __DECL_SIMD___glibc_cospif64
#define __DECL_SIMD___glibc_cospif128
#define __DECL_SIMD___glibc_cospif32x
#define __DECL_SIMD___glibc_cospif64x
#include <math.h>
#undef sinpi
#undef cospi
#endif
