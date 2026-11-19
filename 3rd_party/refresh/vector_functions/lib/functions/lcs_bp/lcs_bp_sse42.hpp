#pragma once

#include "lcs_bp_base.hpp"

#include <nmmintrin.h>
#include <immintrin.h>

#include <vector>
#include <cstdint>

namespace refresh::simd::lcs_bp_details
{
	class lcs_bp_sse42 : public lcs_bp_base
	{
		using bit_vec_t = lcs_bp_base::bit_vec_t;
		using bit_vec_iterator_t = lcs_bp_base::bit_vec_iterator_t;

		// *************************************************************************
		template<unsigned BV_LEN>
		REFRESH_CPU_TARGET_SSE42
		void loop_lcs_unrolled(const uint32_t length, const char* sv1, const char* sv2,
			uint32_t* dist)
		{
			__m128i V, tB, V2, sB;
			__m128i X[BV_LEN];

			__m128i sign64_bit = _mm_set1_epi64x(1ull << 63);
			__m128i ones = _mm_set1_epi64x(~0ull);

			auto pc1 = sv1;
			auto pc2 = sv2;

			for (size_t i = 0; i < BV_LEN; ++i)
				X[i] = ones;

			uint64_t* bm = (uint64_t*)bit_masks;
			uint64_t bm_len = bv_len_alloc;

			for (size_t i = 0; i < length; ++i)
			{
				sB = _mm_setzero_si128();

				auto pX = X;

				uint64_t* pbm1 = bm + *pc1 * bm_len;
				uint64_t* pbm2 = bm + *pc2 * bm_len;

				if constexpr (BV_LEN == 1)
				{
					V = *pX;
					tB = _mm_and_si128(V, _mm_set_epi64x(*pbm2++, *pbm1++));
					V2 = _mm_add_epi64(V, tB);
					*pX++ = _mm_or_si128(V2, _mm_xor_si128(V, tB));
				}
				else
				{
					V = *pX;
					tB = _mm_and_si128(V, _mm_set_epi64x(*pbm2++, *pbm1++));
					V2 = _mm_add_epi64(V, tB);
					sB = _mm_cmpgt_epi64(_mm_xor_si128(V, sign64_bit), _mm_xor_si128(V2, sign64_bit));
					*pX++ = _mm_or_si128(V2, _mm_xor_si128(V, tB));

					for (uint32_t j = 1; j < BV_LEN - 1; ++j)
					{
						V = *pX;
						tB = _mm_and_si128(V, _mm_set_epi64x(*pbm2++, *pbm1++));
						V2 = _mm_sub_epi64(_mm_add_epi64(V, tB), sB);
						sB = _mm_cmpgt_epi64(_mm_xor_si128(V, sign64_bit), _mm_xor_si128(V2, sign64_bit));
						*pX++ = _mm_or_si128(V2, _mm_xor_si128(V, tB));
					}

					V = *pX;
					tB = _mm_and_si128(V, _mm_set_epi64x(*pbm2++, *pbm1++));
					V2 = _mm_sub_epi64(_mm_add_epi64(V, tB), sB);
					*pX++ = _mm_or_si128(V2, _mm_xor_si128(V, tB));
				}

				++pc1; ++pc2;
			}

			dist[0] = dist[1] = 0;

			alignas(32) uint64_t p[2];
			auto pX = X;

			for (uint32_t j = 0; j < BV_LEN; ++j)
			{
				_mm_storeu_si128((__m128i*) p, *pX);
				dist[0] += _mm_popcnt_u64(~p[0]);
				dist[1] += _mm_popcnt_u64(~p[1]);
				++pX;
			}
		}

		// *************************************************************************
		REFRESH_CPU_TARGET_SSE42
		void loop_lcs(const uint32_t length, const char* sv1, const char* sv2,
			uint32_t* dist)
		{
			__m128i V, tB, V2, sB;

			ALIGNED_STACK_ARRAY(__m128i, X, bv_len);

			__m128i sign64_bit = _mm_set1_epi64x(1ull << 63);
			__m128i ones = _mm_set1_epi64x(~0ull);

			auto pc1 = sv1;
			auto pc2 = sv2;

			for (size_t i = 0; i < bv_len; ++i)
				X[i] = ones;

			for (size_t i = 0; i < length; ++i)
			{
				sB = _mm_setzero_si128();

				for (size_t j = 0; j < bv_len; ++j)
				{
					V = X[j];
					tB = _mm_and_si128(V, _mm_set_epi64x(bit_masks[*pc2 * bv_len_alloc + j], bit_masks[*pc1 * bv_len_alloc + j]));
					V2 = _mm_sub_epi64(_mm_add_epi64(V, tB), sB);
					sB = _mm_cmpgt_epi64(_mm_xor_si128(V, sign64_bit), _mm_xor_si128(V2, sign64_bit));
					X[j] = _mm_or_si128(V2, _mm_sub_epi64(V, tB));
				}

				++pc1; ++pc2;
			}

			dist[0] = dist[1] = 0;

			alignas(32) uint64_t p[2];
			for (size_t i = 0; i < bv_len; ++i)
			{
				_mm_storeu_si128((__m128i*) p, X[i]);

				dist[0] += _mm_popcnt_u64(~p[0]);
				dist[1] += _mm_popcnt_u64(~p[1]);
			}
		}

		// *************************************************************************
		void calculate_lcs(const uint32_t length, const char* sv1, const char* sv2,
			uint32_t* dist)
		{
			if (bv_len == 1)	loop_lcs_unrolled<1>(length, sv1, sv2, dist);
			else if (bv_len == 2)	loop_lcs_unrolled<2>(length, sv1, sv2, dist);
			else if (bv_len == 3)	loop_lcs_unrolled<3>(length, sv1, sv2, dist);
			else if (bv_len == 4)	loop_lcs_unrolled<4>(length, sv1, sv2, dist);
			else if (bv_len == 5)	loop_lcs_unrolled<5>(length, sv1, sv2, dist);
			else if (bv_len == 6)	loop_lcs_unrolled<6>(length, sv1, sv2, dist);
			else if (bv_len == 7)	loop_lcs_unrolled<7>(length, sv1, sv2, dist);
			else if (bv_len == 8)	loop_lcs_unrolled<8>(length, sv1, sv2, dist);
			else if (bv_len == 9)	loop_lcs_unrolled<9>(length, sv1, sv2, dist);
			else if (bv_len == 10)	loop_lcs_unrolled<10>(length, sv1, sv2, dist);
			else if (bv_len == 11)	loop_lcs_unrolled<11>(length, sv1, sv2, dist);
			else if (bv_len == 12)	loop_lcs_unrolled<12>(length, sv1, sv2, dist);
			else if (bv_len == 13)	loop_lcs_unrolled<13>(length, sv1, sv2, dist);
			else if (bv_len == 14)	loop_lcs_unrolled<14>(length, sv1, sv2, dist);
			else if (bv_len == 15)	loop_lcs_unrolled<15>(length, sv1, sv2, dist);
			else
				loop_lcs(length, sv1, sv2, dist);
		}

	public:
		// *************************************************************************
		lcs_bp_sse42(uint32_t alphabet_size, uint32_t max_symbol) : lcs_bp_base(alphabet_size, max_symbol)
		{
		}

		// *************************************************************************
		~lcs_bp_sse42()
		{
		}

		// *************************************************************************
		virtual bool set_reference(const char* ref_seq, uint32_t ref_len)
		{
			prepare_bit_masks(ref_seq, ref_len);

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
			calculate_lcs(length, sv1, sv2, dist.data() + 0);
			calculate_lcs(length, sv3, sv4, dist.data() + 2);
			calculate_lcs(length, sv5, sv6, dist.data() + 4);
			calculate_lcs(length, sv7, sv8, dist.data() + 6);
		}
	};
}
