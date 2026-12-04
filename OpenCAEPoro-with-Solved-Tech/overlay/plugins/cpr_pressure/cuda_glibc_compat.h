#pragma once
#include <features.h>

// CUDA 13.1 needs the non-GNU rsqrt declarations on glibc 2.43.
// Restore the GNU pthread declarations required by libstdc++.
#if defined(__GLIBC__) && !defined(__USE_GNU)
#define __USE_GNU 1
#endif
#include <cuda_runtime.h>
