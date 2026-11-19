/*
This file is a part of FAMSA software distributed under GNU GPL 3 licence.
The homepage of the FAMSA project is https://github.com/refresh-bio/FAMSA

Authors: Sebastian Deorowicz, Agnieszka Debudaj-Grabysz, Adam Gudys
*/

#pragma once
#include "AbstractTreeGenerator.h"

#include "../utils/utils.h"

#undef min
#undef max
#include <cmath>
#include <type_traits>
#include <algorithm>

// overloads for converting sequence type to pointer
inline CSequence* seq_to_ptr(CSequence* x) { return x; }
inline CSequence* seq_to_ptr(CSequence& x) { return &x; }

inline CSequenceView* sv_to_ptr(CSequenceView* x) { return x; }
inline CSequenceView* sv_to_ptr(CSequenceView& x) { return &x; }

// dummy implementation
template <class T, Distance measure>
struct Transform {
	//static_assert(0, "Cannot use dummy implementation");
	
	T operator()(uint32_t lcs, uint32_t len1, uint32_t len2) {
		return 0;
	}
};

template <class T>
struct Transform<T, Distance::indel075_div_lcs>{
private:
	std::vector<T> pp_pow075_rec;
	uint32_t cur_pp_size = 0;

	// Set only by the constructor below. When non-null, every indel value this
	// instance will ever be asked about is guaranteed (by the caller) to already be
	// covered by *shared_table, so operator() below never touches pp_pow075_rec/
	// cur_pp_size/pp_extend() at all - no range check, no possibility of ever calling
	// pow() on demand.
	const std::vector<T>* shared_table = nullptr;

	void pp_extend(uint32_t val)
	{
		pp_pow075_rec.resize(val + 1);
		for (; cur_pp_size <= val; ++cur_pp_size)
			pp_pow075_rec[cur_pp_size] = (T) pow(cur_pp_size, 0.75);
	}

public:
	Transform() = default;

	// Opt-in, backward-compatible: every existing caller keeps default-constructing
	// this (on-demand growth, as before, completely unchanged). Only MSTPrim uses this
	// constructor - knowing every sequence length up front, it can size *_shared_table
	// to cover every indel value the whole run will ever produce, once, before
	// spawning worker threads, and share it read-only across all of them (see
	// prepare_pow075_table() in MSTPrim.cpp). That removes both the
	// up-to-N-threads-times redundant pow() calls AND the per-call range check, since
	// it's now guaranteed unnecessary rather than checked at runtime.
	explicit Transform(const std::vector<T>* _shared_table) : shared_table(_shared_table) {}

	T operator()(uint32_t lcs, uint32_t len1, uint32_t len2)
	{
#if 0
		// lcs can never legitimately exceed either sequence's length - if it does, the
		// LCS computation upstream is broken. len1+len2-2*lcs is unsigned arithmetic,
		// so silently letting that invariant break here means it underflows into a huge
		// value that gets handed straight to pp_pow075_rec.resize() below - a confusing
		// length_error/bad_alloc crash far from the actual bug. Surface it here instead,
		// with the values that actually caused it.

		if (lcs > len1 || lcs > len2) {
			throw std::runtime_error(
				"Transform<indel075_div_lcs>: invalid LCS length " + std::to_string(lcs) +
				" exceeds sequence length (len1=" + std::to_string(len1) + ", len2=" + std::to_string(len2) + ")");
		}
#endif

		uint32_t indel = len1 + len2 - 2 * lcs;

		if (shared_table)
		{
			if (lcs)
				return (*shared_table)[indel] / (T)lcs;
			else
				return nextafter(numeric_limits<T>::max(), 0);
		}

		T l = (T) lcs;

		if (indel >= cur_pp_size)
			pp_extend(indel);

		if(l)
			return pp_pow075_rec[indel] / l;
		else
			return nextafter(numeric_limits<T>::max(), 0);
	}
};

template <class T>
struct Transform<T, Distance::indel_div_lcs> {
	T operator()(uint32_t lcs, uint32_t len1, uint32_t len2) {
		T indel = (T) (len1 + len2 - 2 * lcs);

		if (lcs)
			return (T)indel / lcs;
		else
			return nextafter(numeric_limits<T>::max(), 0);
	}
};

template <class T>
struct Transform<T, Distance::pairwise_identity> {
	T operator()(uint32_t lcs, uint32_t len1, uint32_t len2) {
		return (T)lcs / std::min(len1, len2);
	}
};

/*template <class T>
struct Transform<T, Distance::neg_lcs_div_indel> {
	T operator()(uint32_t lcs, uint32_t len1, uint32_t len2) {
		T indel = len1 + len2 - 2 * lcs;
		return indel == 0 ? (-(T)lcs * 1000) : (-(T)lcs / indel); 
	}
};

template <class T>
struct Transform<T, Distance::neg_lcs_div_minlen> {
	T operator()(uint32_t lcs, uint32_t len1, uint32_t len2) {
		return 1.0 - (T)lcs / std::min(len1, len2);
	}
};

template <class T>
struct Transform<T, Distance::neg_lcs_div_len_corrected> {
	T operator()(uint32_t lcs, uint32_t len1, uint32_t len2) {
		// make len1 the longer 
		if (len1 < len2) { std::swap(len1, len2);  }
		
		T d = 1.0 - (T)lcs / len2;

		// MAFFT distance correction
		auto correction = [](T x, T y) ->T { return y / x * 0.1 + 10000 / (x + 10000) + 0.01;  };
		d = d / correction(len1, len2);
		return d;
	}
};*/

template<class T, Distance measure>
struct DistanceToSimilarity {
	Transform<T, measure> transform;
		
	T operator()(uint32_t lcs, uint32_t len1, uint32_t len2) {
		auto val = transform(lcs, len1, len2);
		return (val == 0) ? (lcs * 1000) : (1.0 / val);
	}
};

// *******************************************************************
/*
	seq_type can be:
	- CSequence,
	- CSequence*,
*/
template <class seq_type, class distance_type, typename Transform>
void AbstractTreeGenerator::calculateDistanceVector(
	Transform& transform,
	seq_type& ref,
	seq_type* sequences,
	int n_seqs,
	distance_type* out_vector,
	refresh::simd::lcs_bp_mixin::lcs_bp_base* lcsbp)
{
	std::array<uint32_t, 8> lcs_lens;

	lcsbp->set_reference(seq_to_ptr(ref)->data, seq_to_ptr(ref)->length);

	// process portions of 8 sequences
	for (int j = 0; j < n_seqs / 8; ++j) {
		lcsbp->get_lcs(
			std::max<uint32_t>({ 
				seq_to_ptr(sequences[j * 8 + 0])->length, seq_to_ptr(sequences[j * 8 + 1])->length, seq_to_ptr(sequences[j * 8 + 2])->length, seq_to_ptr(sequences[j * 8 + 3])->length, 
				seq_to_ptr(sequences[j * 8 + 4])->length, seq_to_ptr(sequences[j * 8 + 5])->length, seq_to_ptr(sequences[j * 8 + 6])->length, seq_to_ptr(sequences[j * 8 + 7])->length }),
			seq_to_ptr(sequences[j * 8 + 0])->data,
			seq_to_ptr(sequences[j * 8 + 1])->data,
			seq_to_ptr(sequences[j * 8 + 2])->data,
			seq_to_ptr(sequences[j * 8 + 3])->data,
			seq_to_ptr(sequences[j * 8 + 4])->data,
			seq_to_ptr(sequences[j * 8 + 5])->data,
			seq_to_ptr(sequences[j * 8 + 6])->data,
			seq_to_ptr(sequences[j * 8 + 7])->data,
			lcs_lens);

		for (int k = 0; k < 8; ++k) {
			out_vector[j * 8 + k] = transform(lcs_lens[k], seq_to_ptr(ref)->length, seq_to_ptr(sequences[j * 8 + k])->length);
		}
	}

	// if there is something left
	int n_processed = n_seqs / 8 * 8;
	if (n_processed < n_seqs) {
		lcsbp->get_lcs(
			std::max<uint32_t>({
				(n_processed + 0 < n_seqs) ? seq_to_ptr(sequences[n_processed + 0])->length : 0, (n_processed + 1 < n_seqs) ? seq_to_ptr(sequences[n_processed + 1])->length : 0,
				(n_processed + 2 < n_seqs) ? seq_to_ptr(sequences[n_processed + 2])->length : 0, (n_processed + 3 < n_seqs) ? seq_to_ptr(sequences[n_processed + 3])->length : 0,
				(n_processed + 4 < n_seqs) ? seq_to_ptr(sequences[n_processed + 4])->length : 0, (n_processed + 5 < n_seqs) ? seq_to_ptr(sequences[n_processed + 5])->length : 0,
				(n_processed + 6 < n_seqs) ? seq_to_ptr(sequences[n_processed + 6])->length : 0, (n_processed + 7 < n_seqs) ? seq_to_ptr(sequences[n_processed + 7])->length : 0 }),
//			seq_to_ptr(ref)->data,
			seq_to_ptr(sequences[n_processed + 0])->data,
			(n_processed + 1 < n_seqs) ? seq_to_ptr(sequences[n_processed + 1])->data : seq_to_ptr(sequences[n_processed + 0])->data,
			(n_processed + 2 < n_seqs) ? seq_to_ptr(sequences[n_processed + 2])->data : seq_to_ptr(sequences[n_processed + 0])->data,
			(n_processed + 3 < n_seqs) ? seq_to_ptr(sequences[n_processed + 3])->data : seq_to_ptr(sequences[n_processed + 0])->data,
			(n_processed + 4 < n_seqs) ? seq_to_ptr(sequences[n_processed + 4])->data : seq_to_ptr(sequences[n_processed + 0])->data,
			(n_processed + 5 < n_seqs) ? seq_to_ptr(sequences[n_processed + 5])->data : seq_to_ptr(sequences[n_processed + 0])->data,
			(n_processed + 6 < n_seqs) ? seq_to_ptr(sequences[n_processed + 6])->data : seq_to_ptr(sequences[n_processed + 0])->data,
			(n_processed + 7 < n_seqs) ? seq_to_ptr(sequences[n_processed + 7])->data : seq_to_ptr(sequences[n_processed + 0])->data,
			lcs_lens);

		for (int k = 0; k < 8 && n_processed + k < n_seqs; ++k)
			out_vector[n_processed + k] = transform(lcs_lens[k], seq_to_ptr(ref)->length, seq_to_ptr(sequences[n_processed + k])->length);
	}
}

// *******************************************************************
/*
	seq_type can be:
	- CSequenceView,
	- CSequenceView*,
*/
template <class seq_type, class sv_type, class distance_type, typename Iter, typename Transform>
void AbstractTreeGenerator::calculateDistanceRangeSV(
	Transform& transform,
	seq_type& ref,
	sv_type* sv,
	pair<Iter, Iter> ids_range,
	distance_type* out_vector,
	refresh::simd::lcs_bp_mixin::lcs_bp_base* lcsbp)
{
	std::array<uint32_t, 8> lcs_lens;
	int n_seqs = distance(ids_range.first, ids_range.second);

	auto p_ids = ids_range.first;

	if (n_seqs >= 16)
	{
		tpl_prefetch(sv_to_ptr(sv[*(p_ids + 8)]));
		tpl_prefetch(sv_to_ptr(sv[*(p_ids + 9)]));
		tpl_prefetch(sv_to_ptr(sv[*(p_ids + 10)]));
		tpl_prefetch(sv_to_ptr(sv[*(p_ids + 11)]));
		tpl_prefetch(sv_to_ptr(sv[*(p_ids + 12)]));
		tpl_prefetch(sv_to_ptr(sv[*(p_ids + 13)]));
		tpl_prefetch(sv_to_ptr(sv[*(p_ids + 14)]));
		tpl_prefetch(sv_to_ptr(sv[*(p_ids + 15)]));
	}

	// process portions of 8 sequences
	for (int j = 0; j < n_seqs / 8; ++j, p_ids += 8) {
		if (j + 3 < n_seqs / 8)
		{
			tpl_prefetch(sv_to_ptr(sv[*(p_ids + 16)]));
			tpl_prefetch(sv_to_ptr(sv[*(p_ids + 17)]));
			tpl_prefetch(sv_to_ptr(sv[*(p_ids + 18)]));
			tpl_prefetch(sv_to_ptr(sv[*(p_ids + 19)]));
			tpl_prefetch(sv_to_ptr(sv[*(p_ids + 20)]));
			tpl_prefetch(sv_to_ptr(sv[*(p_ids + 21)]));
			tpl_prefetch(sv_to_ptr(sv[*(p_ids + 22)]));
			tpl_prefetch(sv_to_ptr(sv[*(p_ids + 23)]));
		}

		if (j + 2 < n_seqs / 8)
		{
			// Non-temporal hint: this is a candidate sequence's raw data, read here
			// and by GetLCSBP() below, with little further reuse - fetch the whole
			// sequence (not just its first cache line - see tpl_prefetch_nta_range())
			// without evicting the genuinely hot, reused working set (v_distances,
			// the CSequenceView table, ref's bit masks).
			tpl_prefetch_nta_range<symbol_t>(sv_to_ptr(sv[*(p_ids + 8)])->data, sv_to_ptr(sv[*(p_ids + 8)])->length);
			tpl_prefetch_nta_range<symbol_t>(sv_to_ptr(sv[*(p_ids + 9)])->data, sv_to_ptr(sv[*(p_ids + 9)])->length);
			tpl_prefetch_nta_range<symbol_t>(sv_to_ptr(sv[*(p_ids + 10)])->data, sv_to_ptr(sv[*(p_ids + 10)])->length);
			tpl_prefetch_nta_range<symbol_t>(sv_to_ptr(sv[*(p_ids + 11)])->data, sv_to_ptr(sv[*(p_ids + 11)])->length);
			tpl_prefetch_nta_range<symbol_t>(sv_to_ptr(sv[*(p_ids + 12)])->data, sv_to_ptr(sv[*(p_ids + 12)])->length);
			tpl_prefetch_nta_range<symbol_t>(sv_to_ptr(sv[*(p_ids + 13)])->data, sv_to_ptr(sv[*(p_ids + 13)])->length);
			tpl_prefetch_nta_range<symbol_t>(sv_to_ptr(sv[*(p_ids + 14)])->data, sv_to_ptr(sv[*(p_ids + 14)])->length);
			tpl_prefetch_nta_range<symbol_t>(sv_to_ptr(sv[*(p_ids + 15)])->data, sv_to_ptr(sv[*(p_ids + 15)])->length);
		}

		lcsbp->get_lcs(
			sv_to_ptr(sv[*(p_ids + 0)])->length,		// FIXME: assumed that the 0th sequence is the longest, which is not guaranteed to be true
			sv_to_ptr(sv[*(p_ids + 0)])->data,
			sv_to_ptr(sv[*(p_ids + 1)])->data,
			sv_to_ptr(sv[*(p_ids + 2)])->data,
			sv_to_ptr(sv[*(p_ids + 3)])->data,
			sv_to_ptr(sv[*(p_ids + 4)])->data,
			sv_to_ptr(sv[*(p_ids + 5)])->data,
			sv_to_ptr(sv[*(p_ids + 6)])->data,
			sv_to_ptr(sv[*(p_ids + 7)])->data,
			lcs_lens);

		auto ref_length = seq_to_ptr(ref)->length;

		for (int k = 0; k < 8; ++k)
			out_vector[j * 8 + k] = transform(lcs_lens[k], ref_length, sv_to_ptr(sv[*(p_ids + k)])->length);
	}

	// if there is something left
	int n_processed = n_seqs / 8 * 8;
	if (n_processed < n_seqs) {
		lcsbp->get_lcs(
			sv_to_ptr(sv[*(p_ids + 0)])->length,		// FIXME: assumed that the 0th sequence is the longest, which is not guaranteed to be true
			sv_to_ptr(sv[*(p_ids + 0)])->data,
			(n_processed + 1 < n_seqs) ? sv_to_ptr(sv[*(p_ids + 1)])->data : sv_to_ptr(sv[*(p_ids + 0)])->data,
			(n_processed + 2 < n_seqs) ? sv_to_ptr(sv[*(p_ids + 2)])->data : sv_to_ptr(sv[*(p_ids + 0)])->data,
			(n_processed + 3 < n_seqs) ? sv_to_ptr(sv[*(p_ids + 3)])->data : sv_to_ptr(sv[*(p_ids + 0)])->data,
			(n_processed + 4 < n_seqs) ? sv_to_ptr(sv[*(p_ids + 4)])->data : sv_to_ptr(sv[*(p_ids + 0)])->data,
			(n_processed + 5 < n_seqs) ? sv_to_ptr(sv[*(p_ids + 5)])->data : sv_to_ptr(sv[*(p_ids + 0)])->data,
			(n_processed + 6 < n_seqs) ? sv_to_ptr(sv[*(p_ids + 6)])->data : sv_to_ptr(sv[*(p_ids + 0)])->data,
			(n_processed + 7 < n_seqs) ? sv_to_ptr(sv[*(p_ids + 7)])->data : sv_to_ptr(sv[*(p_ids + 0)])->data,
			lcs_lens);

		for (int k = 0; k < 8 && n_processed + k < n_seqs; ++k)
			out_vector[n_processed + k] = transform(lcs_lens[k], seq_to_ptr(ref)->length, sv_to_ptr(sv[*(p_ids + k)])->length);
	}
}

// *******************************************************************
template <class seq_type, class distance_type, typename Transform>
void AbstractTreeGenerator::calculateDistanceMatrix(
	Transform& transform,
	seq_type* sequences,
	int n_seq, 
	distance_type *out_matrix, 
	refresh::simd::lcs_bp_mixin::lcs_bp_base* lcsbp) {

	for (int row_id = 0; row_id < n_seq; ++row_id) {
		
		size_t row_offset = TriangleMatrix::access(row_id, 0);
		
		calculateDistanceVector<seq_type, distance_type, decltype(transform)>(
			transform,
			sequences[row_id],
			sequences,
			row_id,
			out_matrix + row_offset,
			lcsbp);
	}	
}
