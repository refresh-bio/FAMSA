#pragma once
#include "../vector_functions.hpp"
#include "../cpu_target.hpp"
#include "../variants.hpp"
#include <cstdint>
#include <atomic>
#include <cstddef>
#include <memory>

#include "lcs_bp/lcs_bp_scalar.hpp"

#if defined(__x86_64__) || defined(_M_X64)
#include "lcs_bp/lcs_bp_sse42.hpp"
#include "lcs_bp/lcs_bp_avx.hpp"
#include "lcs_bp/lcs_bp_avx2.hpp"
#include "lcs_bp/lcs_bp_avx512.hpp"
#elif defined(__aarch64__) || defined(_M_ARM64)
#include "lcs_bp/lcs_bp_neon.hpp"
#elif defined(__EMSCRIPTEN__) || defined(__wasi__)
#include "lcs_bp/lcs_bp_wasm.hpp"
#else
#error "Unsupported architecture"
#endif

namespace refresh::simd
{
    using lcs_bp_variant_t = detail::basic_variant_t; //exposed as separate name to be used by caller

    class lcs_bp_mixin
    {
    private:
        using variant_t = lcs_bp_variant_t;

        std::atomic<variant_t> variant_ = variant_t::scalar;

    public:
        using lcs_bp_base = lcs_bp_details::lcs_bp_base;

        std::unique_ptr<lcs_bp_base> get_lcs_bp_class(uint32_t alphabet_size, uint32_t no_valid_symbols) const
        {
#if defined(__x86_64__) || defined(_M_X64)
            if (variant_.load(std::memory_order_acquire) == variant_t::avx512)
                return std::make_unique<lcs_bp_details::lcs_bp_avx512>(alphabet_size, no_valid_symbols);
            else if (variant_.load(std::memory_order_acquire) == variant_t::avx2)
                return std::make_unique<lcs_bp_details::lcs_bp_avx2>(alphabet_size, no_valid_symbols);
            else if (variant_.load(std::memory_order_acquire) == variant_t::avx)
                return std::make_unique<lcs_bp_details::lcs_bp_avx>(alphabet_size, no_valid_symbols);
            else if (variant_.load(std::memory_order_acquire) == variant_t::sse42)
                return std::make_unique<lcs_bp_details::lcs_bp_sse42>(alphabet_size, no_valid_symbols);
#elif defined(__aarch64__) || defined(_M_ARM64)
            if (variant_.load(std::memory_order_acquire) == variant_t::neon)
                return std::make_unique<lcs_bp_details::lcs_bp_neon>(alphabet_size, no_valid_symbols);
#elif defined(__EMSCRIPTEN__) || defined(__wasi__)
            if (variant_.load(std::memory_order_acquire) == variant_t::wasm)
                return std::make_unique<lcs_bp_details::lcs_bp_wasm>(alphabet_size, no_valid_symbols);
#else
#error "Unsupported architecture"
#endif
            else
                return std::make_unique<lcs_bp_details::lcs_bp_scalar>(alphabet_size, no_valid_symbols);
        }

        //mkokot_TODO: consider how to make this private or at least protected (how to make a friend?)
    public:

        void init(const refresh::cpu_feature_mask& cpu)
        {
            using refresh::cpu_feature;

#if defined(__x86_64__) || defined(_M_X64)
            if (cpu.has_all(refresh::make_mask(cpu_feature::AVX512F, cpu_feature::AVX512BW)))
            {
                variant_.store(variant_t::avx512, std::memory_order_release);
            }
            else if (cpu.has_all(refresh::make_mask(cpu_feature::AVX2)))
            {
                variant_.store(variant_t::avx2, std::memory_order_release);
            }
            else if (cpu.has_all(refresh::make_mask(cpu_feature::AVX)))
            {
                variant_.store(variant_t::avx, std::memory_order_release);
            }
            else if (cpu.has_all(refresh::make_mask(cpu_feature::SSE4_2)))
            {
                variant_.store(variant_t::sse42, std::memory_order_release);
            }
#elif defined(__aarch64__) || defined(_M_ARM64)
            if (cpu.has_all(refresh::make_mask(cpu_feature::NEON)))
            {
                variant_.store(variant_t::neon, std::memory_order_release);
            }
#elif defined(__EMSCRIPTEN__) || defined(__wasi__)
            if (true)
            {
                variant_.store(variant_t::wasm, std::memory_order_release);
            }
#else
#error "Unsupported architecture"
#endif
            else
            {
                //scallar fallback
                variant_.store(variant_t::scalar, std::memory_order_release);
            }
        }
    };
}
