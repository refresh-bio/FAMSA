#pragma once
#include <cinttypes>
//The purpose of this file is to define different sets (as enum class) of variants for different mixins.
//The initial idea was to have separate enum class in each mixin, but it seems in most cases we will only use some basic variants
//If needed new mixin should either reuse existing variants or add new ones to this file or just define its own enum class if it is very specific and not reusable
namespace refresh::simd::detail
{
    enum class basic_variant_t : uint8_t
    {
#if defined(__x86_64__) || defined(_M_X64)
        avx512,
        avx2,
        avx,
        sse42,
#elif defined(__aarch64__) || defined(_M_ARM64)
        neon,
#elif defined(__EMSCRIPTEN__) || defined(__wasi__)
        wasm,
#endif
        scalar
    };
}
