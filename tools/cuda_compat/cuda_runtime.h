/* Wrapper around CUDA's cuda_runtime.h.
 * nvcc force-includes cuda_runtime.h before any user -include file, so this
 * wrapper (found first via -I.../tools/cuda_compat) is the only way to get the glibc
 * compatibility fixes in before CUDA's own headers. */
#include "glibc_cuda_compat.h"
#include_next <cuda_runtime.h>
