#pragma once

#include "lcs_bp_base.hpp"
#include "../../cpu_target.hpp"
#include "../../cpu_features.hpp"

#include <nmmintrin.h>
#include <immintrin.h>

#include <vector>
#include <cstdint>
#include <cstring>

namespace refresh::simd::lcs_bp_details
{
#define AVX512_LOADING_MODE 6

#if AVX512_LOADING_MODE==0
#define AVX512_CONSTRUCT_U2(pa, pb, pc, pd) \
    m4A = _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_loadu_si128(pa)), _mm_loadu_si128(pb), 1); \
    m4B = _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_loadu_si128(pc)), _mm_loadu_si128(pd), 1); \
    U2  = _mm512_inserti64x4(_mm512_castsi256_si512(m4A), m4B, 1);
#elif AVX512_LOADING_MODE==1
#define AVX512_CONSTRUCT_U2(pa, pb, pc, pd)		\
	U2 = _mm512_castsi128_si512(*(pa));		\
	U2 = _mm512_inserti64x2(U2, *(pb), 1);	\
	U2 = _mm512_inserti64x2(U2, *(pc), 2);	\
	U2 = _mm512_inserti64x2(U2, *(pd), 3);
#elif AVX512_LOADING_MODE==2
#define AVX512_CONSTRUCT_U2(pa, pb, pc, pd)		\
	m2A = *(pa);								\
	m2B = *(pc);								\
	m4A = _mm256_inserti128_si256(_mm256_zextsi128_si256(m2A), *(pb), 1);	\
	m4B = _mm256_inserti128_si256(_mm256_zextsi128_si256(m2B), *(pd), 1);	\
	U2 = _mm512_inserti64x4(_mm512_zextsi256_si512(m4A), m4B, 1);
#elif AVX512_LOADING_MODE==3
#define AVX512_CONSTRUCT_U2(pa, pb, pc, pd)                  \
    U2 = _mm512_castsi128_si512(_mm_load_si128(pa));         \
    U2 = _mm512_inserti32x4(U2, _mm_load_si128(pb), 1);      \
    U2 = _mm512_inserti32x4(U2, _mm_load_si128(pc), 2);      \
    U2 = _mm512_inserti32x4(U2, _mm_load_si128(pd), 3);
#elif AVX512_LOADING_MODE==4
// Same balanced insert-tree as mode 0 (2x inserti128 -> 1x inserti64x4),
// but with aligned loads instead of unaligned ones. Table entries are always
// 16-byte aligned (precomp_masks is 64-byte aligned and the stride between
// entries is bv_len_alloc * sizeof(__m128i)), so _mm_load_si128 is safe here.
#define AVX512_CONSTRUCT_U2(pa, pb, pc, pd) \
    m4A = _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_load_si128(pa)), _mm_load_si128(pb), 1); \
    m4B = _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_load_si128(pc)), _mm_load_si128(pd), 1); \
    U2  = _mm512_inserti64x4(_mm512_castsi256_si512(m4A), m4B, 1);
#elif AVX512_LOADING_MODE==5
// Same two parallel 128->256 inserts as modes 0/4, but the final 256->512 merge
// uses shuffle_i64x2 instead of inserti64x4. m4A/m4B only have their low 256 bits
// defined after the cast (upper 256 bits of the zmm are unspecified), but the
// imm8 below (0x44) only ever selects lanes 0/1 from each operand, which are the
// defined ones, so this is safe despite the "undefined" upper lanes.
#define AVX512_CONSTRUCT_U2(pa, pb, pc, pd) \
    m4A = _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_load_si128(pa)), _mm_load_si128(pb), 1); \
    m4B = _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_load_si128(pc)), _mm_load_si128(pd), 1); \
    U2  = _mm512_shuffle_i64x2(_mm512_castsi256_si512(m4A), _mm512_castsi256_si512(m4B), 0x44);
#elif AVX512_LOADING_MODE==6
#define AVX512_CONSTRUCT_U2(pa, pb, pc, pd) \
    m4A = _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_load_si128(pa)), _mm_load_si128(pb), 1); \
    m4B = _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_load_si128(pc)), _mm_load_si128(pd), 1); \
    U2  = _mm512_inserti64x4(_mm512_castsi256_si512(m4A), m4B, 1);
#endif

#define AVX512_INTR_LCS_INNER_LOOP_FIRST \
    { \
        V = X[0]; \
        AVX512_CONSTRUCT_U2(pp12, pp34, pp56, pp78) \
        tB = _mm512_and_si512(V, U2); \
        V2 = _mm512_add_epi64(V, tB); \
        sB_mask = _mm512_cmpgt_epu64_mask(V, V2); \
        X[0] = _mm512_ternarylogic_epi64(V2, V, tB, 0xF6); \
    }

#define AVX512_INTR_LCS_INNER_LOOP_SINGLE										\
	{															\
		V = *X;		\
		AVX512_CONSTRUCT_U2(pp12, pp34, pp56, pp78)	\
		tB = _mm512_and_si512(V, U2);				\
		V2 = _mm512_add_epi64(V, tB);												\
		*X = _mm512_ternarylogic_epi64(V2, V, tB, 0xF6);											\
	}

#define AVX512_INTR_LCS_INNER_LOOP(n)										\
	{															\
		V = X[n];		\
		AVX512_CONSTRUCT_U2(pp12+n, pp34+n, pp56+n, pp78+n)	\
		tB = _mm512_and_si512(V, U2);				\
		V2 = _mm512_add_epi64(V, tB); \
		V2 = _mm512_mask_add_epi64(V2, sB_mask, V2, v_one); \
		sB_mask = _mm512_cmpgt_epu64_mask(V, V2); \
		X[n] = _mm512_ternarylogic_epi64(V2, V, tB, 0xF6);											\
	}	

#define AVX512_INTR_LCS_INNER_LOOP_LAST(n)										\
	{															\
		V = X[n];		\
		AVX512_CONSTRUCT_U2(pp12+n, pp34+n, pp56+n, pp78+n)	\
		tB = _mm512_and_si512(V, U2);				\
		V2 = _mm512_add_epi64(V, tB); \
		V2 = _mm512_mask_add_epi64(V2, sB_mask, V2, v_one); \
		X[n] = _mm512_ternarylogic_epi64(V2, V, tB, 0xF6);											\
	}

#define AVX512_INTR_LCS_PP(pc_a, pc_b) \
	(precomp_masks + ((pc_a) * NO_SYMBOLS + (pc_b)) * bv_len)


	class lcs_bp_avx512 : public lcs_bp_base
	{
		using bit_vec_t = lcs_bp_base::bit_vec_t;
		using bit_vec_iterator_t = lcs_bp_base::bit_vec_iterator_t;

		__m128i* precomp_masks{};
		void* raw_precomp_masks{};
		size_t size_precomp_masks{};

		// AVX512-VPOPCNTDQ is not guaranteed by REFRESH_CPU_TARGET_AVX512 (avx512f,avx512bw only),
		// so detect it once and gate the fast popcount path on it at run time.
		bool has_vpopcntdq{};

		// *************************************************************************
		// Vectorized popcount of the LCS "gap" bits, i.e. sum(popcount(~X[j])) per lane,
		// computed for all 8 sequence-pair lanes at once. Requires AVX512-VPOPCNTDQ.
		REFRESH_CPU_TARGET_AVX512_VPOPCNT
		static inline void vpopcnt_reduce(const __m512i* X, size_t n, uint32_t* dist)
		{
			const __m512i ones = _mm512_set1_epi64(~0ull);
			__m512i acc = _mm512_setzero_si512();

			for (size_t j = 0; j < n; ++j)
				acc = _mm512_add_epi64(acc, _mm512_popcnt_epi64(_mm512_xor_si512(X[j], ones)));

			alignas(64) uint64_t d[8];
			_mm512_storeu_si512((__m512i*)d, acc);

			dist[0] = (uint32_t)d[0];
			dist[1] = (uint32_t)d[1];
			dist[2] = (uint32_t)d[2];
			dist[3] = (uint32_t)d[3];
			dist[4] = (uint32_t)d[4];
			dist[5] = (uint32_t)d[5];
			dist[6] = (uint32_t)d[6];
			dist[7] = (uint32_t)d[7];
		}

		// *************************************************************************
		REFRESH_CPU_TARGET_AVX512
		inline void prepare_mask_pairs(const char* ref_seq, size_t ref_len)
		{
			size_t new_size_precomp_masks = bv_len_alloc * sizeof(__m128i) * alphabet_size * alphabet_size;

			bool need_alloc = !raw_precomp_masks;

			if (raw_precomp_masks)
				need_alloc = new_size_precomp_masks > size_precomp_masks;

			if (need_alloc)
			{
				free_aligned(raw_precomp_masks, precomp_masks);

				alloc_aligned(raw_precomp_masks, precomp_masks, new_size_precomp_masks, 64);

				size_precomp_masks = new_size_precomp_masks;
			}

			uint64_t* bm = (uint64_t*)bit_masks;
			uint64_t bm_len = bv_len_alloc;

			for (uint32_t i = 0; i < alphabet_size; ++i)
				for (uint32_t j = 0; j < alphabet_size; ++j)
				{
					__m128i* ptr = precomp_masks + i * alphabet_size * bv_len_alloc + j * bv_len_alloc;
					uint64_t* pbm1 = bm + i * bm_len;
					uint64_t* pbm2 = bm + j * bm_len;

					for (uint32_t k = 0; k < bv_len; ++k)
						*ptr++ = _mm_set_epi64x(*pbm2++, *pbm1++);
				}

#if not (defined(SIMD_AVX) || defined(SIMD_AVX2) || defined(SIMD_AVX512))
			REFRESH_CPU_CLEAR_AVX2_REGISTERS;
#endif
		}

		// *************************************************************************
		template<unsigned BV_LEN>
		REFRESH_CPU_TARGET_AVX512
			void loop_lcs_unrolled(const uint32_t length, const char* sv1, const char* sv2, const char* sv3, const char* sv4, const char* sv5, const char* sv6, const char* sv7, const char* sv8,
				uint32_t* dist)
		{
			alignas(64) __m512i V, tB, V2, U2;
			alignas(64) const __m512i ones = _mm512_set1_epi64(~0ull);
			alignas(64) const __m512i v_one = _mm512_set1_epi64(1);
			alignas(64) __m512i X[BV_LEN];
			alignas(64) __mmask8 sB_mask = 0;
			alignas(64) __m256i m4A, m4B;

			auto pc1 = sv1;
			auto pc2 = sv2;
			auto pc3 = sv3;
			auto pc4 = sv4;
			auto pc5 = sv5;
			auto pc6 = sv6;
			auto pc7 = sv7;
			auto pc8 = sv8;

			REFRESH_UNROLL(BV_LEN)
			for (size_t i = 0; i < BV_LEN; ++i)
				X[i] = ones;

			size_t i = 0;
			
			for (; i < length; ++i)
			{
				__m128i* pp12 = precomp_masks + (*pc1 * alphabet_size + *pc2) * bv_len_alloc;
				__m128i* pp34 = precomp_masks + (*pc3 * alphabet_size + *pc4) * bv_len_alloc;
				__m128i* pp56 = precomp_masks + (*pc5 * alphabet_size + *pc6) * bv_len_alloc;
				__m128i* pp78 = precomp_masks + (*pc7 * alphabet_size + *pc8) * bv_len_alloc;

/*				if constexpr (BV_LEN == 1)
				{
					V = *X;		
					AVX512_CONSTRUCT_U2(pp12, pp34, pp56, pp78)	
					tB = _mm512_and_si512(V, U2);				
					V2 = _mm512_add_epi64(V, tB);												
					* X = _mm512_ternarylogic_epi64(V2, V, tB, 0xF6);											
				}
				else
				{
					V = X[0]; 
					AVX512_CONSTRUCT_U2(pp12, pp34, pp56, pp78) 
					tB = _mm512_and_si512(V, U2); 
					V2 = _mm512_add_epi64(V, tB); 
					sB_mask = _mm512_cmpgt_epu64_mask(V, V2); 
					X[0] = _mm512_ternarylogic_epi64(V2, V, tB, 0xF6); 

					for (uint32_t j = 1; j < BV_LEN - 1; ++j)
					{
						V = X[j];		
						AVX512_CONSTRUCT_U2(pp12 + j, pp34 + j, pp56 + j, pp78 + j)	
						tB = _mm512_and_si512(V, U2);				
						V2 = _mm512_add_epi64(V, tB); 
						V2 = _mm512_mask_add_epi64(V2, sB_mask, V2, v_one); 
						sB_mask = _mm512_cmpgt_epu64_mask(V, V2); 
						X[j] = _mm512_ternarylogic_epi64(V2, V, tB, 0xF6);
					}

					V = X[BV_LEN - 1];
					AVX512_CONSTRUCT_U2(pp12 + BV_LEN - 1, pp34 + BV_LEN - 1, pp56 + BV_LEN - 1, pp78 + BV_LEN - 1)
					tB = _mm512_and_si512(V, U2);				
					V2 = _mm512_add_epi64(V, tB); 
					V2 = _mm512_mask_add_epi64(V2, sB_mask, V2, v_one); 
					X[BV_LEN - 1] = _mm512_ternarylogic_epi64(V2, V, tB, 0xF6);
				}*/

				if constexpr (BV_LEN == 1)		AVX512_INTR_LCS_INNER_LOOP_SINGLE
				else if constexpr (BV_LEN > 0)	AVX512_INTR_LCS_INNER_LOOP_FIRST;
				if constexpr (BV_LEN == 2)		AVX512_INTR_LCS_INNER_LOOP_LAST(1)
				else if constexpr (BV_LEN > 1)	AVX512_INTR_LCS_INNER_LOOP(1);
				if constexpr (BV_LEN == 3)		AVX512_INTR_LCS_INNER_LOOP_LAST(2)
				else if constexpr (BV_LEN > 2)	AVX512_INTR_LCS_INNER_LOOP(2);
				if constexpr (BV_LEN == 4)		AVX512_INTR_LCS_INNER_LOOP_LAST(3)
				else if constexpr (BV_LEN > 3)	AVX512_INTR_LCS_INNER_LOOP(3);
				if constexpr (BV_LEN == 5)		AVX512_INTR_LCS_INNER_LOOP_LAST(4)
				else if constexpr (BV_LEN > 4)	AVX512_INTR_LCS_INNER_LOOP(4);
				if constexpr (BV_LEN == 6)		AVX512_INTR_LCS_INNER_LOOP_LAST(5)
				else if constexpr (BV_LEN > 5)	AVX512_INTR_LCS_INNER_LOOP(5);
				if constexpr (BV_LEN == 7)		AVX512_INTR_LCS_INNER_LOOP_LAST(6)
				else if constexpr (BV_LEN > 6)	AVX512_INTR_LCS_INNER_LOOP(6);
				if constexpr (BV_LEN == 8)		AVX512_INTR_LCS_INNER_LOOP_LAST(7)
				else if constexpr (BV_LEN > 7)	AVX512_INTR_LCS_INNER_LOOP(7);
				if constexpr (BV_LEN == 9)		AVX512_INTR_LCS_INNER_LOOP_LAST(8)
				else if constexpr (BV_LEN > 8)	AVX512_INTR_LCS_INNER_LOOP(8);
				if constexpr (BV_LEN == 10)		AVX512_INTR_LCS_INNER_LOOP_LAST(9)
				else if constexpr (BV_LEN > 9)	AVX512_INTR_LCS_INNER_LOOP(9);
				if constexpr (BV_LEN == 11)		AVX512_INTR_LCS_INNER_LOOP_LAST(10)
				else if constexpr (BV_LEN > 10)	AVX512_INTR_LCS_INNER_LOOP(10);
				if constexpr (BV_LEN == 12)		AVX512_INTR_LCS_INNER_LOOP_LAST(11)
				else if constexpr (BV_LEN > 11)	AVX512_INTR_LCS_INNER_LOOP(11);
				if constexpr (BV_LEN == 13)		AVX512_INTR_LCS_INNER_LOOP_LAST(12)
				else if constexpr (BV_LEN > 12)	AVX512_INTR_LCS_INNER_LOOP(12);
				if constexpr (BV_LEN == 14)		AVX512_INTR_LCS_INNER_LOOP_LAST(13)
				else if constexpr (BV_LEN > 13)	AVX512_INTR_LCS_INNER_LOOP(13);
				if constexpr (BV_LEN == 15)		AVX512_INTR_LCS_INNER_LOOP_LAST(14)
				else if constexpr (BV_LEN > 14)	AVX512_INTR_LCS_INNER_LOOP(14);
				if constexpr (BV_LEN == 16)		AVX512_INTR_LCS_INNER_LOOP_LAST(15)
				else if constexpr (BV_LEN > 15)	AVX512_INTR_LCS_INNER_LOOP(15);
				if constexpr (BV_LEN == 17)		AVX512_INTR_LCS_INNER_LOOP_LAST(16)
				else if constexpr (BV_LEN > 16)	AVX512_INTR_LCS_INNER_LOOP(16);
				if constexpr (BV_LEN == 18)		AVX512_INTR_LCS_INNER_LOOP_LAST(17)
				else if constexpr (BV_LEN > 17)	AVX512_INTR_LCS_INNER_LOOP(17);
				if constexpr (BV_LEN == 19)		AVX512_INTR_LCS_INNER_LOOP_LAST(18)
				else if constexpr (BV_LEN > 18)	AVX512_INTR_LCS_INNER_LOOP(18);
				if constexpr (BV_LEN == 20)		AVX512_INTR_LCS_INNER_LOOP_LAST(19)
				else if constexpr (BV_LEN > 19)	AVX512_INTR_LCS_INNER_LOOP(19);
				if constexpr (BV_LEN == 21)		AVX512_INTR_LCS_INNER_LOOP_LAST(20)
				else if constexpr (BV_LEN > 20)	AVX512_INTR_LCS_INNER_LOOP(20);
				if constexpr (BV_LEN == 22)		AVX512_INTR_LCS_INNER_LOOP_LAST(21)
				else if constexpr (BV_LEN > 21)	AVX512_INTR_LCS_INNER_LOOP(21);
				if constexpr (BV_LEN == 23)		AVX512_INTR_LCS_INNER_LOOP_LAST(22)
				else if constexpr (BV_LEN > 22)	AVX512_INTR_LCS_INNER_LOOP(22);
				if constexpr (BV_LEN == 24)		AVX512_INTR_LCS_INNER_LOOP_LAST(23)
				else if constexpr (BV_LEN > 23)	AVX512_INTR_LCS_INNER_LOOP(23);
				if constexpr (BV_LEN == 25)		AVX512_INTR_LCS_INNER_LOOP_LAST(24)
				else if constexpr (BV_LEN > 24)	AVX512_INTR_LCS_INNER_LOOP(24);
				if constexpr (BV_LEN == 26)		AVX512_INTR_LCS_INNER_LOOP_LAST(25)
				else if constexpr (BV_LEN > 25)	AVX512_INTR_LCS_INNER_LOOP(25);
				if constexpr (BV_LEN == 27)		AVX512_INTR_LCS_INNER_LOOP_LAST(26)
				else if constexpr (BV_LEN > 26)	AVX512_INTR_LCS_INNER_LOOP(26);
				if constexpr (BV_LEN == 28)		AVX512_INTR_LCS_INNER_LOOP_LAST(27)
				else if constexpr (BV_LEN > 27)	AVX512_INTR_LCS_INNER_LOOP(27);
				if constexpr (BV_LEN == 29)		AVX512_INTR_LCS_INNER_LOOP_LAST(28)
				else if constexpr (BV_LEN > 28)	AVX512_INTR_LCS_INNER_LOOP(28);
				if constexpr (BV_LEN == 30)		AVX512_INTR_LCS_INNER_LOOP_LAST(29)
				else if constexpr (BV_LEN > 29)	AVX512_INTR_LCS_INNER_LOOP(29);
				if constexpr (BV_LEN == 31)		AVX512_INTR_LCS_INNER_LOOP_LAST(30)
				else if constexpr (BV_LEN > 30)	AVX512_INTR_LCS_INNER_LOOP(30);
				if constexpr (BV_LEN == 32)		AVX512_INTR_LCS_INNER_LOOP_LAST(31)
				else if constexpr (BV_LEN > 31)	AVX512_INTR_LCS_INNER_LOOP(31);

				++pc1; ++pc2; ++pc3; ++pc4; ++pc5; ++pc6; ++pc7; ++pc8;
			}

			if (has_vpopcntdq)
			{
				vpopcnt_reduce(X, BV_LEN, dist);
			}
			else
			{
				dist[0] = dist[1] = dist[2] = dist[3] = dist[4] = dist[5] = dist[6] = dist[7] = 0;

				alignas(64) uint64_t p[8];
				auto pX = X;

				for (uint32_t j = 0; j < BV_LEN; ++j)
				{
					_mm512_storeu_si512((__m512i*)p, X[j]);
					dist[0] += _mm_popcnt_u64(~p[0]);
					dist[1] += _mm_popcnt_u64(~p[1]);
					dist[2] += _mm_popcnt_u64(~p[2]);
					dist[3] += _mm_popcnt_u64(~p[3]);
					dist[4] += _mm_popcnt_u64(~p[4]);
					dist[5] += _mm_popcnt_u64(~p[5]);
					dist[6] += _mm_popcnt_u64(~p[6]);
					dist[7] += _mm_popcnt_u64(~p[7]);
					++pX;;
				}
			}

#if not (defined(SIMD_AVX) || defined(SIMD_AVX2) || defined(SIMD_AVX512))
			REFRESH_CPU_CLEAR_AVX2_REGISTERS;
#endif
		}

		// *************************************************************************
		REFRESH_CPU_TARGET_AVX512
			void loop_lcs(const uint32_t length, const char* sv1, const char* sv2, const char* sv3, const char* sv4, const char* sv5, const char* sv6, const char* sv7, const char* sv8,
				uint32_t* dist)
		{
			__m512i V, tB, V2, U2;
			alignas(64) __m256i m4A, m4B;

			alignas(64) const __m512i ones = _mm512_set1_epi64(~0ull);
			alignas(64) const __m512i v_one = _mm512_set1_epi64(1);

			ALIGNED_STACK_ARRAY(__m512i, X, bv_len);

			auto pc1 = sv1;
			auto pc2 = sv2;
			auto pc3 = sv3;
			auto pc4 = sv4;
			auto pc5 = sv5;
			auto pc6 = sv6;
			auto pc7 = sv7;
			auto pc8 = sv8;

			for (size_t i = 0; i < bv_len; ++i)
				X[i] = ones;

			for (size_t i = 0; i < length; ++i)
			{
				alignas(64) __mmask8 sB_mask = 0;

				__m128i* pp12 = precomp_masks + (*pc1 * alphabet_size + *pc2) * bv_len_alloc;
				__m128i* pp34 = precomp_masks + (*pc3 * alphabet_size + *pc4) * bv_len_alloc;
				__m128i* pp56 = precomp_masks + (*pc5 * alphabet_size + *pc6) * bv_len_alloc;
				__m128i* pp78 = precomp_masks + (*pc7 * alphabet_size + *pc8) * bv_len_alloc;

				for (size_t j = 0; j < bv_len; ++j)
				{
					V = X[j];
					AVX512_CONSTRUCT_U2(pp12 + j, pp34 + j, pp56 + j, pp78 + j);
					tB = _mm512_and_si512(V, U2);
					V2 = _mm512_add_epi64(V, tB);
					V2 = _mm512_mask_add_epi64(V2, sB_mask, V2, v_one);
					sB_mask = _mm512_cmpgt_epu64_mask(V, V2);
					X[j] = _mm512_ternarylogic_epi64(V2, V, tB, 0xF6);
				}
				++pc1; ++pc2; ++pc3; ++pc4; ++pc5; ++pc6; ++pc7; ++pc8;
			}

			if (has_vpopcntdq)
			{
				vpopcnt_reduce(X, bv_len, dist);
			}
			else
			{
				dist[0] = dist[1] = dist[2] = dist[3] = dist[4] = dist[5] = dist[6] = dist[7] = 0;

				alignas(64) uint64_t p[8];
#ifdef _MSC_VER					// Visual C++

				for (size_t i = 0; i < bv_len; ++i)
				{
					_mm512_storeu_si512((__m512i*)p, X[i]);

					dist[0] += _mm_popcnt_u64(~p[0]);
					dist[1] += _mm_popcnt_u64(~p[1]);
					dist[2] += _mm_popcnt_u64(~p[2]);
					dist[3] += _mm_popcnt_u64(~p[3]);
					dist[4] += _mm_popcnt_u64(~p[4]);
					dist[5] += _mm_popcnt_u64(~p[5]);
					dist[6] += _mm_popcnt_u64(~p[6]);
					dist[7] += _mm_popcnt_u64(~p[7]);
				}
#else
#ifdef __GNUC__
				for (size_t i = 0; i < bv_len; ++i)
				{
					_mm512_storeu_si512((__m512i*)p, X[i]);

					dist[0] += _mm_popcnt_u64(~p[0]);
					dist[1] += _mm_popcnt_u64(~p[1]);
					dist[2] += _mm_popcnt_u64(~p[2]);
					dist[3] += _mm_popcnt_u64(~p[3]);
					dist[4] += _mm_popcnt_u64(~p[4]);
					dist[5] += _mm_popcnt_u64(~p[5]);
					dist[6] += _mm_popcnt_u64(~p[6]);
					dist[7] += _mm_popcnt_u64(~p[7]);
				}
#else
				for (size_t i = 0; i < bv_len; ++i)
				{
					_mm512_storeu_si512((__m512i*) p, X[i]);
					for (int v = 0; v < 8; ++v)
						for (uint64_t T = ~p[v]; T; T &= T - 1)
							++res[v];
				}
#endif
#endif
			}

#if not (defined(SIMD_AVX) || defined(SIMD_AVX2) || defined(SIMD_AVX512))
			REFRESH_CPU_CLEAR_AVX2_REGISTERS;
#endif
		}

		// *************************************************************************
		void calculate_lcs(const uint32_t length, const char* sv1, const char* sv2, const char* sv3, const char* sv4, const char* sv5, const char* sv6, const char* sv7, const char* sv8,
			uint32_t* dist)
		{
			if (bv_len == 1)	loop_lcs_unrolled<1>(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
			else if (bv_len == 2)	loop_lcs_unrolled<2>(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
			else if (bv_len == 3)	loop_lcs_unrolled<3>(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
			else if (bv_len == 4)	loop_lcs_unrolled<4>(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
			else if (bv_len == 5)	loop_lcs_unrolled<5>(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
			else if (bv_len == 6)	loop_lcs_unrolled<6>(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
			else if (bv_len == 7)	loop_lcs_unrolled<7>(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
			else if (bv_len == 8)	loop_lcs_unrolled<8>(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
			else if (bv_len == 9)	loop_lcs_unrolled<9>(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
			else if (bv_len == 10)	loop_lcs_unrolled<10>(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
			else if (bv_len == 11)	loop_lcs_unrolled<11>(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
			else if (bv_len == 12)	loop_lcs_unrolled<12>(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
			else if (bv_len == 13)	loop_lcs_unrolled<13>(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
			else if (bv_len == 14)	loop_lcs_unrolled<14>(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
			else if (bv_len == 15)	loop_lcs_unrolled<15>(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
			else
				loop_lcs(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist);
		}

	public:
		// *************************************************************************
		lcs_bp_avx512(uint32_t alphabet_size, uint32_t max_symbol) : lcs_bp_base(alphabet_size, max_symbol)
		{
			has_vpopcntdq = refresh::detect_cpu_features().test(refresh::cpu_feature::AVX512VPOPCNTDQ);
		}

		// *************************************************************************
		~lcs_bp_avx512()
		{
			free_aligned(raw_precomp_masks, precomp_masks);
		}

		// *************************************************************************
		virtual bool set_reference(const char* ref_seq, uint32_t ref_len)
		{
			prepare_bit_masks(ref_seq, ref_len);
			prepare_mask_pairs(ref_seq, ref_len);

			return true;
		}

		// *************************************************************************
		virtual void release_reference()
		{
		}

		// *************************************************************************
		virtual void get_lcs(const uint32_t length, const char* sv1, const char* sv2, const char* sv3, const char* sv4, const char* sv5, const char* sv6, const char* sv7, const char* sv8,
			std::array<uint32_t, 8>& dist)
		{
			calculate_lcs(length, sv1, sv2, sv3, sv4, sv5, sv6, sv7, sv8, dist.data());
		}
	};
}

#undef AVX512_INTR_POP_CNT_LOOP
#undef AVX512_INTR_LCS_INNER_LOOP_FIRST
#undef AVX512_INTR_LCS_INNER_LOOP_SINGLE
#undef AVX512_INTR_LCS_INNER_LOOP
#undef AVX512_INTR_LCS_INNER_LOOP_LAST
