#pragma once
#include <stdexcept>
#include <algorithm>
#include <cstdint>
#include <cinttypes>
#include <array>

#define REFRESH_UNROLL_STRINGIFY_HELPER(x) #x
#define REFRESH_UNROLL_STRINGIFY(x) REFRESH_UNROLL_STRINGIFY_HELPER(x)

#if defined(__clang__)
#define REFRESH_UNROLL(N) _Pragma(REFRESH_UNROLL_STRINGIFY(unroll N))
#elif defined(__GNUC__)
// GCC's "#pragma GCC unroll N" cannot accept an N that depends on a template
// parameter - GCC evaluates the pragma's argument before template instantiation,
// so a dependent expression (even a bare template parameter, as used at every
// call site in this header: BV_LEN / BV_LEN_2) is rejected with:
//   "#pragma GCC unroll requires an assignment-expression that evaluates to
//    a non-negative integral constant less than 65535"
// This is a known, still-open GCC limitation (see GCC PR c++/102855 - Clang,
// MSVC and ICC all support this, GCC does not). There is no pragma-based
// workaround, so make it a no-op for GCC; GCC's optimizer still tends to
// unroll these small, compile-time-constant-trip-count loops on its own at
// -O2/-O3 without the hint.
#define REFRESH_UNROLL(N)
#elif defined(_MSC_VER)
#define REFRESH_UNROLL(N) __pragma(loop(unroll, N))
#else
#define REFRESH_UNROLL(N)
#endif

using namespace std;

namespace refresh::simd::lcs_bp_details
{
#if defined(_MSC_VER)
#include <malloc.h>
#define STACK_ALLOC(n) _alloca(n)
#else
	// GCC, Clang, oraz Emscripten (kt�ry te� jest oparty na Clangu)
#define STACK_ALLOC(n) __builtin_alloca(n)
#endif

#include <cstdint>
#include <cstddef>

	template <typename T>
	inline T* stack_align_up(void* raw) {
		std::uintptr_t addr = reinterpret_cast<std::uintptr_t>(raw);
		addr = (addr + alignof(T) - 1) & ~(std::uintptr_t)(alignof(T) - 1);
		return reinterpret_cast<T*>(addr);
	}

#define ALIGNED_STACK_ARRAY(T, name, count)                               \
    void* name##_raw = STACK_ALLOC(sizeof(T) * (count) + alignof(T) - 1); \
    T* name = stack_align_up<T>(name##_raw)

	class lcs_bp_base
	{
	protected:
		using bit_vec_t = uint64_t;
		using bit_vec_iterator_t = bit_vec_t*;

		uint32_t alphabet_size;
		uint32_t no_valid_symbols;

		uint32_t bv_len_alloc{};
		uint32_t bv_len{};

		bit_vec_t* bit_masks = nullptr;
		bit_vec_t* raw_bit_masks = nullptr;

		bit_vec_iterator_t* s0bm = nullptr;

		// Templated on the caller's actual pointer types (raw allocation pointer
		// T1*, aligned-view pointer T2*) instead of taking char*& and having
		// callers reinterpret_cast their (possibly differently-typed, e.g.
		// __m128i*) pointer variables to char*& at the call site. That old
		// pattern reinterpreted an existing typed pointer object through a
		// mismatched reference type, which is exactly what -Wstrict-aliasing's
		// "dereferencing type-punned pointer" warning flags (the write to
		// ptr_aligned inside the function counts as a write through the
		// reference). Templating removes the need for any cast at call sites.
		template <typename T1, typename T2>
		void alloc_aligned(T1*& ptr_raw, T2*& ptr_aligned, size_t size, size_t alignment)
		{
			ptr_raw = (T1*)malloc(size + alignment);
			if (!ptr_raw)
				throw std::bad_alloc();
			ptr_aligned = (T2*)(((uintptr_t)ptr_raw + alignment - 1) & ~(uintptr_t)(alignment - 1));
		}

		template <typename T1, typename T2>
		void free_aligned(T1*& ptr_raw, T2*& ptr_aligned)
		{
			if (ptr_raw)
				free(ptr_raw);

			ptr_raw = nullptr;
			ptr_aligned = nullptr;
		}

		void prepare_bit_masks(const char* ref_seq, uint32_t ref_len)
		{
			bv_len = (ref_len + 63) / 64;

			if (bv_len > bv_len_alloc)
			{
				bv_len_alloc = bv_len;

				free_aligned(raw_bit_masks, bit_masks);
				alloc_aligned(raw_bit_masks, bit_masks, bv_len_alloc * sizeof(bit_vec_t) * alphabet_size, 64);

				for (uint32_t i = 0; i < alphabet_size; ++i)
					s0bm[i] = bit_masks + bv_len_alloc * i;
			}

			fill_n(bit_masks, bv_len_alloc * alphabet_size, (bit_vec_t)0);

			for (size_t i = 0; i < ref_len; ++i)
				if (uint8_t(ref_seq[i]) < no_valid_symbols)
					s0bm[uint8_t(ref_seq[i])][i / 64] |= ((bit_vec_t)1) << (i % 64);
		}

	public:
		lcs_bp_base(uint32_t alphabet_size, uint32_t no_valid_symbols) :
			alphabet_size(alphabet_size), no_valid_symbols(no_valid_symbols)
		{
			s0bm = new bit_vec_iterator_t[alphabet_size];
		}
		
		virtual ~lcs_bp_base()
		{
			delete[] s0bm;

			free_aligned(raw_bit_masks, bit_masks);
		}

		virtual bool set_reference(const char* ref_seq, uint32_t ref_len) = 0;
		virtual void release_reference() = 0;
		virtual void get_lcs(const uint32_t length, const char *sv1, const char *sv2, const char *sv3, const char *sv4, const char *sv5, const char *sv6, const char *sv7, const char *sv8,
			std::array<uint32_t, 8>& dist) = 0;
	};
}