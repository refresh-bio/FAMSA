#pragma once

#ifdef _MSC_VER
#define REFRESH_CPU_TARGET_SCALAR
#define REFRESH_CPU_TARGET_SSE42
#define REFRESH_CPU_TARGET_AVX
#define REFRESH_CPU_TARGET_AVX2
#define REFRESH_CPU_TARGET_AVX512
#define REFRESH_CPU_TARGET_AVX512_VPOPCNT
#define REFRESH_CPU_CLEAR_AVX2_REGISTERS _mm256_zeroupper();
#define REFRESH_CPU_TARGET_NEON
#else
#define REFRESH_CPU_TARGET_SCALAR __attribute__((target("default")))
#define REFRESH_CPU_TARGET_SSE42  __attribute__((target("sse4.2")))
#define REFRESH_CPU_TARGET_AVX    __attribute__((target("avx")))
#define REFRESH_CPU_TARGET_AVX2   __attribute__((target("avx2")))
#define REFRESH_CPU_TARGET_AVX512 __attribute__((target("avx512f,avx512bw")))
#define REFRESH_CPU_TARGET_AVX512_VPOPCNT __attribute__((target("avx512f,avx512bw,avx512vpopcntdq")))
#define REFRESH_CPU_CLEAR_AVX2_REGISTERS _mm256_zeroupper();
#define REFRESH_CPU_TARGET_NEON
#endif