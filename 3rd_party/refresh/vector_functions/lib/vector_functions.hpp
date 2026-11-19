#pragma once
#include "cpu_features.hpp"
#include "singleton.hpp"
#include <shared_mutex>
#include <mutex>
#include <initializer_list>
#include <utility>
#include <tuple>

#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#elif defined(__aarch64__) || defined(_M_ARM64)
#include <arm_neon.h>
#elif defined(__EMSCRIPTEN__) || defined(__wasi__)
#include <wasm_simd128.h>
#endif

#ifndef REFRESH_FORCEINLINE
#if defined(_MSC_VER)
#define REFRESH_FORCEINLINE __forceinline
#elif defined(__GNUC__) || defined(__clang__)
#define REFRESH_FORCEINLINE inline __attribute__((always_inline))
#else
#define REFRESH_FORCEINLINE inline
#endif
#endif

//mkokot_TODO: review if we should remove something from this code

namespace refresh::simd
{

    template<typename Iterator>
	constexpr bool is_uint8_t_ptr_v =
        std::is_pointer_v<Iterator> &&
        std::is_same_v<std::remove_cv_t<std::remove_pointer_t<Iterator>>, uint8_t>;

    template<typename Derived, typename... Mixins>
    class vector_functions {
    public:
        // Returns the feature mask reported by the hardware.
        cpu_feature_mask hw_features() const { return hw_; }

        // Returns the currently active feature mask.
        cpu_feature_mask active_features() const {
            std::shared_lock lock(mutex_);
            return active_;
        }

        // Lower the active feature set to 'requested & hw'.
        // Cannot raise features above what the hardware supports.
        // Reinitialises all mixin dispatch tables under the write lock.
        void select_features(cpu_feature_mask requested) {
            {
                std::unique_lock lock(mutex_);
                active_ = requested & hw_;
            }
            init_all();
        }

        // Restore the active feature set to the full hardware capability.
        void reset_features() {
            {
                std::unique_lock lock(mutex_);
                active_ = hw_;
            }
            init_all();
        }

    protected:
        vector_functions()
#if not (defined(__EMSCRIPTEN__) || defined(__wasi__))
            : hw_(detect_cpu_features())
            , active_(hw_)
#endif
        {
        }
        ~vector_functions() = default;

        // Called by the concrete constructor after all bases are
        // fully constructed.  Must NOT be called from
        // vector_functions() itself - mixin sub-objects do not
        // exist yet at that point.
        void init_all() {
            const cpu_feature_mask cpu = active_features();
            init_all_impl(cpu, std::index_sequence_for<Mixins...>{});
        }

    private:
        // Retrieve the I-th mixin type from the pack.
        template<std::size_t I>
        using MixinAt = std::tuple_element_t<I, std::tuple<Mixins...>>;

        // Return a reference to the I-th mixin sub-object.
        // Uses implicit pointer conversion to avoid a static_cast
        // pack expansion that triggers GCC 13 ICE (cp/class.cc:602).
        template<std::size_t I>
        MixinAt<I>& mixin_ref() {
            MixinAt<I>* p = static_cast<Derived*>(this);
            return *p;
        }

        template<std::size_t... Is>
        void init_all_impl(const cpu_feature_mask& cpu,
            std::index_sequence<Is...>) {
            (mixin_ref<Is>().init(cpu), ...);
        }

        mutable std::shared_mutex mutex_;
        cpu_feature_mask hw_;      // immutable after construction
        cpu_feature_mask active_;  // may be lowered by select_features()
    };


    // ============================================================
    // MixinGroup
    //
    // Inherits publicly from all Mixins so the user class gets
    // every mixin's methods without repeating the list.
    // ============================================================
    template<typename... mixins>
    struct mixin_group : public mixins... {};

} // namespace refresh::simd


// ============================================================
// VECTOR_CLASS macro
//
// Declares a complete singleton class from a mixin list.
//
// Example (vec_oper.hpp):
//
//   VECTOR_CLASS(SIMDFunctions,
//       CountEolMixin<SIMDFunctions>,
//       Fun6Mixin<SIMDFunctions>);
//
//   // Named proxy type for Intellisense with with_static():
//   using SIMDFunctions_proxy = refresh::simd::StaticProxy<
//       CountEolMixin<SIMDFunctions>::CountEolRuntimeProxy<SIMDFunctions>,
//       Fun6Mixin<SIMDFunctions>::Fun6RuntimeProxy<SIMDFunctions>>;
//
// Usage:
//   auto& obj = SIMDFunctions::instance();
//
//   // 1. Dynamic dispatch:
//   obj.count_eol(ptr, len);
//
//   // 2. Runtime proxy (with_static) - switch once outside hot loop:
//   obj.with_static([&](auto& proxy) { my_heavy_loop(proxy); });
//
//   // 3. Compile-time mask (with_mask) - true static dispatch:
//   obj.with_mask<make_mask(cpu_feature::AVX2, cpu_feature::BMI2)>(
//       [&](auto& proxy) { my_heavy_loop(proxy); });
// ============================================================
#define VECTOR_CLASS(ClassName, ...)                                       \
class ClassName                                                            \
    : public refresh::simd::vector_functions<ClassName, __VA_ARGS__>       \
    , public refresh::singleton<ClassName>                                 \
    , public refresh::simd::mixin_group<__VA_ARGS__> {                     \
    friend class refresh::singleton<ClassName>;                            \
    friend class refresh::simd::vector_functions<ClassName, __VA_ARGS__>;  \
    ClassName()  { this->init_all(); }                                     \
    ~ClassName() = default;                                                \
}
