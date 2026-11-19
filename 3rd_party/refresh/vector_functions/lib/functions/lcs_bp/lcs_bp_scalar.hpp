#pragma once

#include "lcs_bp_base.hpp"

#include <vector>
#include <cstdint>

namespace refresh::simd::lcs_bp_details
{
	class lcs_bp_scalar : public lcs_bp_base
	{
		using bit_vec_t = lcs_bp_base::bit_vec_t;
		using bit_vec_iterator_t = lcs_bp_base::bit_vec_iterator_t;

		// *************************************************************************
		template<unsigned BV_LEN>
		void loop_lcs_unrolled(const uint32_t length, const char* sv,
			uint32_t& dist)
		{
			bit_vec_t V, tB, V2, sB;
			bit_vec_t* X = (bit_vec_t*)alloca(BV_LEN * sizeof(bit_vec_t));

			for (size_t i = 0; i < BV_LEN; ++i)
				X[i] = ~(uint64_t)0;

			auto pc = sv;

			for (size_t i = 0; i < length; ++i)
			{
				uint8_t c = uint8_t(*pc++);
				if (c >= no_valid_symbols)
					continue;

				sB = (bit_vec_t)0;
				auto s0b = s0bm[c];
				auto pX = X;

				for(uint32_t j = 0; j < BV_LEN; ++j)
				{
					V = *pX;					
					tB = V & *s0b++;			
					V2 = V + tB + sB;			
					sB = V2 < V;				
					* pX++ = V2 | (V - tB);		
				}
			}

			dist = 0;

			auto pX = X;

			for(uint32_t i = 0; i < BV_LEN; ++i)
			{
				for (V = ~*pX; V; V &= V - 1)
					++dist;
				pX++;
			}
		}

		// *************************************************************************
		void loop_lcs(const uint32_t length, const char* sv,
			uint32_t& dist)
		{
			bit_vec_t V, tB, V2, sB;

			bit_vec_t *X = (bit_vec_t*) alloca(bv_len * sizeof(bit_vec_t));

			for (size_t i = 0; i < bv_len; ++i)
				X[i] = ~(uint64_t)0;

			auto pc = sv;

			for (size_t i = 0; i < length; ++i)
			{
				uint8_t c = uint8_t(*pc++);
				if(c >= no_valid_symbols)
					continue;

				sB = (bit_vec_t)0;
				auto s0b = s0bm[c];
				auto pX = X;

				for (size_t j = 0; j < bv_len; ++j)
				{
					V = *pX;
					tB = V & *s0b++;
					V2 = V + tB + sB;
					sB = V2 < V;
					*pX++ = V2 | (V - tB);
				}
			}

			dist = 0;

			for (size_t i = 0; i < bv_len; ++i)
				for (V = ~X[i]; V; V &= V - 1)
					++dist;
		}

		// *************************************************************************
		void calculate_lcs(const uint32_t length, const char* sv,
			uint32_t& dist)
		{
			if (bv_len == 1)	loop_lcs_unrolled<1>(length, sv, dist);
			else if (bv_len == 2)	loop_lcs_unrolled<2>(length, sv, dist);
			else if (bv_len == 3)	loop_lcs_unrolled<3>(length, sv, dist);
			else if (bv_len == 4)	loop_lcs_unrolled<4>(length, sv, dist);
			else if (bv_len == 5)	loop_lcs_unrolled<5>(length, sv, dist);
			else if (bv_len == 6)	loop_lcs_unrolled<6>(length, sv, dist);
			else if (bv_len == 7)	loop_lcs_unrolled<7>(length, sv, dist);
			else if (bv_len == 8)	loop_lcs_unrolled<8>(length, sv, dist);
			else if (bv_len == 9)	loop_lcs_unrolled<9>(length, sv, dist);
			else if (bv_len == 10)	loop_lcs_unrolled<10>(length, sv, dist);
			else if (bv_len == 11)	loop_lcs_unrolled<11>(length, sv, dist);
			else if (bv_len == 12)	loop_lcs_unrolled<12>(length, sv, dist);
			else if (bv_len == 13)	loop_lcs_unrolled<13>(length, sv, dist);
			else if (bv_len == 14)	loop_lcs_unrolled<14>(length, sv, dist);
			else if (bv_len == 15)	loop_lcs_unrolled<15>(length, sv, dist);
			else					loop_lcs(length, sv, dist);
		}

	public:
		// *************************************************************************
		lcs_bp_scalar(uint32_t alphabet_size, uint32_t no_valid_symbols) : lcs_bp_base(alphabet_size, no_valid_symbols)
		{
		}

		// *************************************************************************
		~lcs_bp_scalar()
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
			calculate_lcs(length, sv1, dist[0]);
			calculate_lcs(length, sv2, dist[1]);
			calculate_lcs(length, sv3, dist[2]);
			calculate_lcs(length, sv4, dist[3]);
			calculate_lcs(length, sv5, dist[4]);
			calculate_lcs(length, sv6, dist[5]);
			calculate_lcs(length, sv7, dist[6]);
			calculate_lcs(length, sv8, dist[7]);
		}
	};
}
