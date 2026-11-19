#pragma once

#include "lcs_bp_base.hpp"

#include <arm_neon.h>

#include <vector>
#include <cstdint>

namespace refresh::simd::lcs_bp_details
{
	// *************************************************************************
	inline uint32_t lcs_bp_popcount64(uint64_t x)
	{
#if defined(__GNUC__) || defined(__clang__)
		return (uint32_t)__builtin_popcountll(x);
#else
		uint32_t c = 0;
		for (; x; x &= x - 1)
			++c;
		return c;
#endif
	}

	class lcs_bp_neon : public lcs_bp_base
	{
		using bit_vec_t = lcs_bp_base::bit_vec_t;
		using bit_vec_iterator_t = lcs_bp_base::bit_vec_iterator_t;

		// *************************************************************************
		template<unsigned BV_LEN>
		REFRESH_CPU_TARGET_NEON
		void loop_lcs_unrolled(const uint32_t length, const char* sv1, const char* sv2,
			uint32_t* dist)
		{
			int64x2_t V, tB, V2, sB;
			int64x2_t X[BV_LEN];

			int64x2_t sign64_bit = vdupq_n_s64((int64_t)(1ull << 63));
			int64x2_t ones = vdupq_n_s64((int64_t)(~0ull));

			auto pc1 = sv1;
			auto pc2 = sv2;

			for (size_t i = 0; i < BV_LEN; ++i)
				X[i] = ones;

			uint64_t* bm = (uint64_t*)bit_masks;
			uint64_t bm_len = bv_len_alloc;

			for (size_t i = 0; i < length; ++i)
			{
				sB = vdupq_n_s64(0);

				auto pX = X;

				uint64_t* pbm1 = bm + *pc1 * bm_len;
				uint64_t* pbm2 = bm + *pc2 * bm_len;

				// Note: vcombine_s64(lo, hi) -> pbm1 goes to lane 0 (low), pbm2 to lane 1 (high),
				// matching _mm_set_epi64x(*pbm2, *pbm1) used by the AVX/AVX2 versions.
				if constexpr (BV_LEN == 1)
				{
					V = *pX;
					tB = vandq_s64(V, vcombine_s64(vcreate_s64(*pbm1++), vcreate_s64(*pbm2++)));
					V2 = vaddq_s64(V, tB);
					*pX++ = vorrq_s64(V2, veorq_s64(V, tB));
				}
				else
				{
					V = *pX;
					tB = vandq_s64(V, vcombine_s64(vcreate_s64(*pbm1++), vcreate_s64(*pbm2++)));
					V2 = vaddq_s64(V, tB);
					sB = (int64x2_t)vcgtq_s64(veorq_s64(V, sign64_bit), veorq_s64(V2, sign64_bit));
					*pX++ = vorrq_s64(V2, veorq_s64(V, tB));

					for (uint32_t j = 1; j < BV_LEN - 1; ++j)
					{
						V = *pX;
						tB = vandq_s64(V, vcombine_s64(vcreate_s64(*pbm1++), vcreate_s64(*pbm2++)));
						V2 = vsubq_s64(vaddq_s64(V, tB), sB);
						sB = (int64x2_t)vcgtq_s64(veorq_s64(V, sign64_bit), veorq_s64(V2, sign64_bit));
						*pX++ = vorrq_s64(V2, veorq_s64(V, tB));
					}

					V = *pX;
					tB = vandq_s64(V, vcombine_s64(vcreate_s64(*pbm1++), vcreate_s64(*pbm2++)));
					V2 = vsubq_s64(vaddq_s64(V, tB), sB);
					*pX++ = vorrq_s64(V2, veorq_s64(V, tB));
				}

				++pc1; ++pc2;
			}

			dist[0] = dist[1] = 0;

			alignas(32) uint64_t p[2];
			auto pX = X;

			for (uint32_t j = 0; j < BV_LEN; ++j)
			{
				vst1q_s64((int64_t*)p, *pX);
				dist[0] += lcs_bp_popcount64(~p[0]);
				dist[1] += lcs_bp_popcount64(~p[1]);
				++pX;
			}
		}

		// *************************************************************************
		REFRESH_CPU_TARGET_NEON
		void loop_lcs(const uint32_t length, const char* sv1, const char* sv2,
			uint32_t* dist)
		{
			int64x2_t V, tB, V2, sB;

			ALIGNED_STACK_ARRAY(int64x2_t, X, bv_len);

			int64x2_t sign64_bit = vdupq_n_s64((int64_t)(1ull << 63));
			int64x2_t ones = vdupq_n_s64((int64_t)(~0ull));

			auto pc1 = sv1;
			auto pc2 = sv2;

			for (size_t i = 0; i < bv_len; ++i)
				X[i] = ones;

			for (size_t i = 0; i < length; ++i)
			{
				sB = vdupq_n_s64(0);

				for (size_t j = 0; j < bv_len; ++j)
				{
					V = X[j];
					tB = vandq_s64(V, vcombine_s64(vcreate_s64(bit_masks[*pc1 * bv_len_alloc + j]), vcreate_s64(bit_masks[*pc2 * bv_len_alloc + j])));
					V2 = vsubq_s64(vaddq_s64(V, tB), sB);
					sB = (int64x2_t)vcgtq_s64(veorq_s64(V, sign64_bit), veorq_s64(V2, sign64_bit));
					X[j] = vorrq_s64(V2, vsubq_s64(V, tB));
				}

				++pc1; ++pc2;
			}

			dist[0] = dist[1] = 0;

			alignas(32) uint64_t p[2];
			for (size_t i = 0; i < bv_len; ++i)
			{
				vst1q_s64((int64_t*)p, X[i]);

				dist[0] += lcs_bp_popcount64(~p[0]);
				dist[1] += lcs_bp_popcount64(~p[1]);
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
		lcs_bp_neon(uint32_t alphabet_size, uint32_t max_symbol) : lcs_bp_base(alphabet_size, max_symbol)
		{
		}

		// *************************************************************************
		~lcs_bp_neon()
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
