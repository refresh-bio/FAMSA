#pragma once

#include "lcs_bp_base.hpp"

#include <nmmintrin.h>
#include <immintrin.h>

#include <vector>
#include <cstdint>
#include <cstring>

namespace refresh::simd::lcs_bp_details
{
#define AVX2_INTR_POP_CNT_LOOP						\
	{												\
		_mm256_storeu_si256((__m256i*) p, *pX);		\
		res[0] += POPCNT(~p[0]);				\
		res[1] += POPCNT(~p[1]);				\
		res[2] += POPCNT(~p[2]);				\
		res[3] += POPCNT(~p[3]);				\
		++pX;										\
	}

#define AVX2_INTR_LCS_INNER_LOOP_FIRST										\
	{															\
		V = *X;		\
		U2 = _mm256_set_m128i(*pp34, *pp12);	\
		tB = _mm256_and_si256(V, U2);				\
		V2 = _mm256_add_epi64(V, tB);												\
		sB = _mm256_cmpgt_epi64(_mm256_xor_si256(V, sign64_bit), _mm256_xor_si256(V2, sign64_bit));		\
		*X = _mm256_or_si256(V2, _mm256_xor_si256(V, tB));											\
	}	

#define AVX2_INTR_LCS_INNER_LOOP_SINGLE										\
	{															\
		V = *X;		\
		U2 = _mm256_set_m128i(*pp34, *pp12);	\
		tB = _mm256_and_si256(V, U2);				\
		V2 = _mm256_add_epi64(V, tB);												\
		*X = _mm256_or_si256(V2, _mm256_xor_si256(V, tB));											\
	}	

#define AVX2_INTR_LCS_INNER_LOOP(n)										\
	{															\
		V = X[n];		\
		U2 = _mm256_set_m128i(pp34[n], pp12[n]);	\
		tB = _mm256_and_si256(V, U2);				\
		V2 = _mm256_sub_epi64(_mm256_add_epi64(V, tB), sB);												\
		sB = _mm256_cmpgt_epi64(_mm256_xor_si256(V, sign64_bit), _mm256_xor_si256(V2, sign64_bit));		\
		X[n] = _mm256_or_si256(V2, _mm256_xor_si256(V, tB));											\
	}	
#define AVX2_INTR_LCS_INNER_LOOP_LAST(n)										\
	{															\
		V = X[n];		\
		U2 = _mm256_set_m128i(pp34[n], pp12[n]);	\
		tB = _mm256_and_si256(V, U2);				\
		V2 = _mm256_sub_epi64(_mm256_add_epi64(V, tB), sB);												\
		X[n] = _mm256_or_si256(V2, _mm256_xor_si256(V, tB));											\
	}	
	
	class lcs_bp_avx2 : public lcs_bp_base
		{
			using bit_vec_t = lcs_bp_base::bit_vec_t;
			using bit_vec_iterator_t = lcs_bp_base::bit_vec_iterator_t;

			__m128i* precomp_masks{};
			void* raw_precomp_masks{};
			size_t size_precomp_masks{};

			// *************************************************************************
			REFRESH_CPU_TARGET_AVX2
			inline void prepare_mask_pairs(const char *ref_seq, size_t ref_len)
			{
				size_t new_size_precomp_masks = bv_len_alloc * sizeof(__m128i) * alphabet_size * alphabet_size;

				bool need_alloc = !raw_precomp_masks;

				if (raw_precomp_masks)
					need_alloc = new_size_precomp_masks > size_precomp_masks;

				if (need_alloc)
				{
					free_aligned(raw_precomp_masks, precomp_masks);

					alloc_aligned(raw_precomp_masks, precomp_masks, new_size_precomp_masks, 32);

					size_precomp_masks = new_size_precomp_masks;
				}

				uint64_t* bm = (uint64_t*)bit_masks;
				const uint64_t bm_len = bv_len_alloc;

				for (uint32_t i = 0; i < alphabet_size; ++i)
				{
					uint64_t* pbm1 = bm + i * bm_len;

					__m128i* base_ptr = precomp_masks + i * alphabet_size * bv_len_alloc;

					for (uint32_t j = 0; j < alphabet_size; ++j)
					{
						__m128i* ptr = base_ptr + j * bv_len_alloc;
						uint64_t* pbm2 = bm + j * bm_len;

						for (uint32_t k = 0; k < bv_len; ++k)
							*ptr++ = _mm_set_epi64x(pbm2[k], pbm1[k]);
					}
				}
			}

			// *************************************************************************
			template<unsigned BV_LEN>
			REFRESH_CPU_TARGET_AVX2
			void loop_lcs_unrolled(const uint32_t length, const char* sv1, const char* sv2, const char* sv3, const char* sv4,
				uint32_t* dist)
			{
				alignas(32) __m256i V, tB, V2, sB, U2;
				alignas(32) const __m256i sign64_bit = _mm256_set1_epi64x(1ull << 63);
				alignas(32) const __m256i ones = _mm256_set1_epi64x(~0ull);
				alignas(32) __m256i X[BV_LEN];

				auto pc1 = sv1;
				auto pc2 = sv2;
				auto pc3 = sv3;
				auto pc4 = sv4;

				REFRESH_UNROLL(BV_LEN)
				for (size_t i = 0; i < BV_LEN; ++i)
					X[i] = ones;

				for (size_t i = 0; i < length; ++i)
				{
					__m128i* pp12 = precomp_masks + (*pc1 * alphabet_size + *pc2) * bv_len_alloc;
					__m128i* pp34 = precomp_masks + (*pc3 * alphabet_size + *pc4) * bv_len_alloc;

/*					if constexpr (BV_LEN == 1)
					{
						V = *X;		
						U2 = _mm256_set_m128i(*pp34, *pp12);	
						tB = _mm256_and_si256(V, U2);		
						V2 = _mm256_add_epi64(V, tB);		
						*X = _mm256_or_si256(V2, _mm256_xor_si256(V, tB));											
					}
					else
					{
						V = *X;		
						U2 = _mm256_set_m128i(*pp34, *pp12);	
						tB = _mm256_and_si256(V, U2);				
						V2 = _mm256_add_epi64(V, tB);												
						sB = _mm256_cmpgt_epi64(_mm256_xor_si256(V, sign64_bit), _mm256_xor_si256(V2, sign64_bit));		
						*X = _mm256_or_si256(V2, _mm256_xor_si256(V, tB));

						constexpr uint32_t BV_LEN_2 = BV_LEN - 2;
						REFRESH_UNROLL(BV_LEN_2)
						for (uint32_t j = 1; j < BV_LEN - 1; ++j)
						{
							V = X[j];		
							U2 = _mm256_set_m128i(pp34[j], pp12[j]);	
							tB = _mm256_and_si256(V, U2);				
							V2 = _mm256_sub_epi64(_mm256_add_epi64(V, tB), sB);												
							sB = _mm256_cmpgt_epi64(_mm256_xor_si256(V, sign64_bit), _mm256_xor_si256(V2, sign64_bit));		
							X[j] = _mm256_or_si256(V2, _mm256_xor_si256(V, tB));
						}

						V = X[BV_LEN - 1];
						U2 = _mm256_set_m128i(pp34[BV_LEN - 1], pp12[BV_LEN - 1]);
						tB = _mm256_and_si256(V, U2);				
						V2 = _mm256_sub_epi64(_mm256_add_epi64(V, tB), sB);												
						X[BV_LEN - 1] = _mm256_or_si256(V2, _mm256_xor_si256(V, tB));
					}
						*/

					if constexpr (BV_LEN == 1)		AVX2_INTR_LCS_INNER_LOOP_SINGLE
					else if constexpr (BV_LEN > 0)	AVX2_INTR_LCS_INNER_LOOP_FIRST;
					if constexpr (BV_LEN == 2)		AVX2_INTR_LCS_INNER_LOOP_LAST(1)
					else if constexpr (BV_LEN > 1)	AVX2_INTR_LCS_INNER_LOOP(1);
					if constexpr (BV_LEN == 3)		AVX2_INTR_LCS_INNER_LOOP_LAST(2)
					else if constexpr (BV_LEN > 2)	AVX2_INTR_LCS_INNER_LOOP(2);
					if constexpr (BV_LEN == 4)		AVX2_INTR_LCS_INNER_LOOP_LAST(3)
					else if constexpr (BV_LEN > 3)	AVX2_INTR_LCS_INNER_LOOP(3);
					if constexpr (BV_LEN == 5)		AVX2_INTR_LCS_INNER_LOOP_LAST(4)
					else if constexpr (BV_LEN > 4)	AVX2_INTR_LCS_INNER_LOOP(4);
					if constexpr (BV_LEN == 6)		AVX2_INTR_LCS_INNER_LOOP_LAST(5)
					else if constexpr (BV_LEN > 5)	AVX2_INTR_LCS_INNER_LOOP(5);
					if constexpr (BV_LEN == 7)		AVX2_INTR_LCS_INNER_LOOP_LAST(6)
					else if constexpr (BV_LEN > 6)	AVX2_INTR_LCS_INNER_LOOP(6);
					if constexpr (BV_LEN == 8)		AVX2_INTR_LCS_INNER_LOOP_LAST(7)
					else if constexpr (BV_LEN > 7)	AVX2_INTR_LCS_INNER_LOOP(7);
					if constexpr (BV_LEN == 9)		AVX2_INTR_LCS_INNER_LOOP_LAST(8)
					else if constexpr (BV_LEN > 8)	AVX2_INTR_LCS_INNER_LOOP(8);
					if constexpr (BV_LEN == 10)		AVX2_INTR_LCS_INNER_LOOP_LAST(9)
					else if constexpr (BV_LEN > 9)	AVX2_INTR_LCS_INNER_LOOP(9);
					if constexpr (BV_LEN == 11)		AVX2_INTR_LCS_INNER_LOOP_LAST(10)
					else if constexpr (BV_LEN > 10)	AVX2_INTR_LCS_INNER_LOOP(10);
					if constexpr (BV_LEN == 12)		AVX2_INTR_LCS_INNER_LOOP_LAST(11)
					else if constexpr (BV_LEN > 11)	AVX2_INTR_LCS_INNER_LOOP(11);
					if constexpr (BV_LEN == 13)		AVX2_INTR_LCS_INNER_LOOP_LAST(12)
					else if constexpr (BV_LEN > 12)	AVX2_INTR_LCS_INNER_LOOP(12);
					if constexpr (BV_LEN == 14)		AVX2_INTR_LCS_INNER_LOOP_LAST(13)
					else if constexpr (BV_LEN > 13)	AVX2_INTR_LCS_INNER_LOOP(13);
					if constexpr (BV_LEN == 15)		AVX2_INTR_LCS_INNER_LOOP_LAST(14)
					else if constexpr (BV_LEN > 14)	AVX2_INTR_LCS_INNER_LOOP(14);
					if constexpr (BV_LEN == 16)		AVX2_INTR_LCS_INNER_LOOP_LAST(15)
					else if constexpr (BV_LEN > 15)	AVX2_INTR_LCS_INNER_LOOP(15);
					if constexpr (BV_LEN == 17)		AVX2_INTR_LCS_INNER_LOOP_LAST(16)
					else if constexpr (BV_LEN > 16)	AVX2_INTR_LCS_INNER_LOOP(16);
					if constexpr (BV_LEN == 18)		AVX2_INTR_LCS_INNER_LOOP_LAST(17)
					else if constexpr (BV_LEN > 17)	AVX2_INTR_LCS_INNER_LOOP(17);
					if constexpr (BV_LEN == 19)		AVX2_INTR_LCS_INNER_LOOP_LAST(18)
					else if constexpr (BV_LEN > 18)	AVX2_INTR_LCS_INNER_LOOP(18);
					if constexpr (BV_LEN == 20)		AVX2_INTR_LCS_INNER_LOOP_LAST(19)
					else if constexpr (BV_LEN > 19)	AVX2_INTR_LCS_INNER_LOOP(19);
					if constexpr (BV_LEN == 21)		AVX2_INTR_LCS_INNER_LOOP_LAST(20)
					else if constexpr (BV_LEN > 20)	AVX2_INTR_LCS_INNER_LOOP(20);
					if constexpr (BV_LEN == 22)		AVX2_INTR_LCS_INNER_LOOP_LAST(21)
					else if constexpr (BV_LEN > 21)	AVX2_INTR_LCS_INNER_LOOP(21);
					if constexpr (BV_LEN == 23)		AVX2_INTR_LCS_INNER_LOOP_LAST(22)
					else if constexpr (BV_LEN > 22)	AVX2_INTR_LCS_INNER_LOOP(22);
					if constexpr (BV_LEN == 24)		AVX2_INTR_LCS_INNER_LOOP_LAST(23)
					else if constexpr (BV_LEN > 23)	AVX2_INTR_LCS_INNER_LOOP(23);
					if constexpr (BV_LEN == 25)		AVX2_INTR_LCS_INNER_LOOP_LAST(24)
					else if constexpr (BV_LEN > 24)	AVX2_INTR_LCS_INNER_LOOP(24);
					if constexpr (BV_LEN == 26)		AVX2_INTR_LCS_INNER_LOOP_LAST(25)
					else if constexpr (BV_LEN > 25)	AVX2_INTR_LCS_INNER_LOOP(25);
					if constexpr (BV_LEN == 27)		AVX2_INTR_LCS_INNER_LOOP_LAST(26)
					else if constexpr (BV_LEN > 26)	AVX2_INTR_LCS_INNER_LOOP(26);
					if constexpr (BV_LEN == 28)		AVX2_INTR_LCS_INNER_LOOP_LAST(27)
					else if constexpr (BV_LEN > 27)	AVX2_INTR_LCS_INNER_LOOP(27);
					if constexpr (BV_LEN == 29)		AVX2_INTR_LCS_INNER_LOOP_LAST(28)
					else if constexpr (BV_LEN > 28)	AVX2_INTR_LCS_INNER_LOOP(28);
					if constexpr (BV_LEN == 30)		AVX2_INTR_LCS_INNER_LOOP_LAST(29)
					else if constexpr (BV_LEN > 29)	AVX2_INTR_LCS_INNER_LOOP(29);
					if constexpr (BV_LEN == 31)		AVX2_INTR_LCS_INNER_LOOP_LAST(30)
					else if constexpr (BV_LEN > 30)	AVX2_INTR_LCS_INNER_LOOP(30);
					if constexpr (BV_LEN == 32)		AVX2_INTR_LCS_INNER_LOOP_LAST(31)
					else if constexpr (BV_LEN > 31)	AVX2_INTR_LCS_INNER_LOOP(31);

					++pc1; ++pc2; ++pc3; ++pc4;
				}

				dist[0] = dist[1] = dist[2] = dist[3] = 0;

				alignas(32) uint64_t p[4];
				auto pX = X;


				REFRESH_UNROLL(BV_LEN)
				for (uint32_t j = 0; j < BV_LEN; ++j)
				{
					_mm256_storeu_si256((__m256i*) p, *pX);		
					dist[0] += _mm_popcnt_u64(~p[0]);				
					dist[1] += _mm_popcnt_u64(~p[1]);				
					dist[2] += _mm_popcnt_u64(~p[2]);				
					dist[3] += _mm_popcnt_u64(~p[3]);				
					++pX;;
				}
			}

			// *************************************************************************
			REFRESH_CPU_TARGET_AVX2
				void loop_lcs(const uint32_t length, const char* sv1, const char* sv2, const char* sv3, const char* sv4,
					uint32_t* dist)
			{
				__m256i V, tB, V2, sB, U2;

				ALIGNED_STACK_ARRAY(__m256i, X, bv_len);

				__m256i sign64_bit = _mm256_set1_epi64x(1ull << 63);
				__m256i ones = _mm256_set1_epi64x(~0ull);

				auto pc1 = sv1;
				auto pc2 = sv2;
				auto pc3 = sv3;
				auto pc4 = sv4;

				for (size_t i = 0; i < bv_len; ++i)
					X[i] = ones;

				for (size_t i = 0; i < length; ++i)
				{
					sB = _mm256_setzero_si256();

					__m128i* pp12 = precomp_masks + (*pc1 * alphabet_size + *pc2) * bv_len_alloc;
					__m128i* pp34 = precomp_masks + (*pc3 * alphabet_size + *pc4) * bv_len_alloc;

					for (size_t j = 0; j < bv_len; ++j)
					{
						V = X[j];
						U2 = _mm256_set_m128i(*pp34++, *pp12++);
						tB = _mm256_and_si256(V, U2);
						V2 = _mm256_sub_epi64(_mm256_add_epi64(V, tB), sB);
						sB = _mm256_cmpgt_epi64(_mm256_xor_si256(V, sign64_bit), _mm256_xor_si256(V2, sign64_bit));
						X[j] = _mm256_or_si256(V2, _mm256_sub_epi64(V, tB));
					}
					++pc1; ++pc2; ++pc3; ++pc4;
				}

				dist[0] = dist[1] = dist[2] = dist[3] = 0;

				alignas(32) uint64_t p[4];
#ifdef _MSC_VER					// Visual C++

				for (size_t i = 0; i < bv_len; ++i)
				{
					_mm256_storeu_si256((__m256i*) p, X[i]);

					dist[0] += _mm_popcnt_u64(~p[0]);
					dist[1] += _mm_popcnt_u64(~p[1]);
					dist[2] += _mm_popcnt_u64(~p[2]);
					dist[3] += _mm_popcnt_u64(~p[3]);
				}
#else
#ifdef __GNUC__
				for (size_t i = 0; i < bv_len; ++i)
				{
					_mm256_storeu_si256((__m256i*) p, X[i]);

					dist[0] += _mm_popcnt_u64(~p[0]);
					dist[1] += _mm_popcnt_u64(~p[1]);
					dist[2] += _mm_popcnt_u64(~p[2]);
					dist[3] += _mm_popcnt_u64(~p[3]);
				}
#else
				for (size_t i = 0; i < bv_len; ++i)
				{
					_mm256_storeu_si256((__m256i*) p, X[i]);
					for (int v = 0; v < 4; ++v)
						for (uint64_t T = ~p[v]; T; T &= T - 1)
							++res[v];
				}
#endif
#endif			
			}

			// *************************************************************************
			void calculate_lcs(const uint32_t length, const char* sv1, const char* sv2, const char* sv3, const char* sv4,
				uint32_t* dist)
			{
				if (bv_len == 1)	loop_lcs_unrolled<1>(length, sv1, sv2, sv3, sv4, dist);
				else if (bv_len == 2)	loop_lcs_unrolled<2>(length, sv1, sv2, sv3, sv4, dist);
				else if (bv_len == 3)	loop_lcs_unrolled<3>(length, sv1, sv2, sv3, sv4, dist);
				else if (bv_len == 4)	loop_lcs_unrolled<4>(length, sv1, sv2, sv3, sv4, dist);
				else if (bv_len == 5)	loop_lcs_unrolled<5>(length, sv1, sv2, sv3, sv4, dist);
				else if (bv_len == 6)	loop_lcs_unrolled<6>(length, sv1, sv2, sv3, sv4, dist);
				else if (bv_len == 7)	loop_lcs_unrolled<7>(length, sv1, sv2, sv3, sv4, dist);
				else if (bv_len == 8)	loop_lcs_unrolled<8>(length, sv1, sv2, sv3, sv4, dist);
				else if (bv_len == 9)	loop_lcs_unrolled<9>(length, sv1, sv2, sv3, sv4, dist);
				else if (bv_len == 10)	loop_lcs_unrolled<10>(length, sv1, sv2, sv3, sv4, dist);
				else if (bv_len == 11)	loop_lcs_unrolled<11>(length, sv1, sv2, sv3, sv4, dist);
				else if (bv_len == 12)	loop_lcs_unrolled<12>(length, sv1, sv2, sv3, sv4, dist);
				else if (bv_len == 13)	loop_lcs_unrolled<13>(length, sv1, sv2, sv3, sv4, dist);
				else if (bv_len == 14)	loop_lcs_unrolled<14>(length, sv1, sv2, sv3, sv4, dist);
				else if (bv_len == 15)	loop_lcs_unrolled<15>(length, sv1, sv2, sv3, sv4, dist);
				else
					loop_lcs(length, sv1, sv2, sv3, sv4, dist);
			}

		public:
			// *************************************************************************
			lcs_bp_avx2(uint32_t alphabet_size, uint32_t max_symbol) : lcs_bp_base(alphabet_size, max_symbol)
			{
			}

			// *************************************************************************
			~lcs_bp_avx2()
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
				calculate_lcs(length, sv1, sv2, sv3, sv4, dist.data() + 0);
				calculate_lcs(length, sv5, sv6, sv7, sv8, dist.data() + 4);
			}
		};
}

#undef AVX2_INTR_POP_CNT_LOOP
#undef AVX2_INTR_LCS_INNER_LOOP_FIRST
#undef AVX2_INTR_LCS_INNER_LOOP_SINGLE
#undef AVX2_INTR_LCS_INNER_LOOP
#undef AVX2_INTR_LCS_INNER_LOOP_LAST
