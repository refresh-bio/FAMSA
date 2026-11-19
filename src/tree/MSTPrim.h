/*
This file is a part of FAMSA software distributed under GNU GPL 3 licence.
The homepage of the FAMSA project is https://github.com/refresh-bio/FAMSA

Authors: Sebastian Deorowicz, Agnieszka Debudaj-Grabysz, Adam Gudys
*/

#pragma once

#include "AbstractTreeGenerator.h"
#include "IPartialGenerator.h"

#include <array>
#include <vector>
#include <stack>
#include <utility>
#include <mutex>
#include <condition_variable>
#include <queue>
#include <tuple>
#include <list>
#include <limits>
#include <functional>
#include <iterator>
#include <algorithm>
#include "math.h"

#define FAMSA_NUMA_REPLICATE_SEQ_DATA
//#define FAMSA_USE_HIERARCHICAL_BARRIER

// Opt-in (compile with -DFAMSA_USE_HIERARCHICAL_BARRIER, or just uncomment): makes the
// worker rendezvous in MSTPrim::run_view() use refresh::threads::utils::hierarchical_spin_barrier
// instead of the plain spin_barrier. Threads register with the L3-domain (CCD) they got
// pinned to by thread_affinity_group, so cross-CCD/Infinity-Fabric traffic on the barrier's
// atomics is reduced to one rendezvous per CCD plus a small top-level one, instead of every
// thread hammering the same cache lines. Not available under wasm/emscripten (no thread_affinity
// there, so there is no CCD assignment to register with).
//#define FAMSA_USE_HIERARCHICAL_BARRIER

class MSTPartitioner
{
public:
	using iterator = std::vector<int>::iterator;
	using const_iterator = std::vector<int>::const_iterator;

private:
	vector<int> items;
	vector<int> pos;
	vector<int> part_boundaries;

	int64_t n_present{};
	int64_t n_threads;
	int64_t n_parts;
	int64_t min_part_size;

	// How many consecutive *id values* share one 64B cache line in the caller's v_distances[]
	// array (e.g. 64/sizeof(dist_t)), passed in by the caller since MSTPartitioner otherwise
	// has no idea what type it's ultimately being used to index. <= 1 disables the check.
	int ids_per_cache_line;

//	int cur_part_size = 0;

	// Nudges each interior boundary in part_boundaries (already trimmed/padded to
	// [0 .. items.size()]) forward, one `items` position at a time, until items[boundary-1]
	// and items[boundary] - the actual ids at the tail of one part and the head of the next -
	// no longer fall in the same ids_per_cache_line-wide group.
	//
	// Why ids and not positions: the workers that end up owning the parts on either side of a
	// boundary write to v_distances[id] for every live id in their own range, concurrently with
	// each other. If the last id of one part and the first id of the next share a cache line,
	// those two threads bounce that line back and forth every round even though they never
	// touch the same id - false sharing. Simply rounding the *position* boundary to a multiple
	// of ids_per_cache_line is not enough once densify() has run at least once: from then on
	// items[] holds a subsequence of the original ids (removed ids are dropped, the rest keep
	// their original id, i.e. are not renumbered/shifted), so position and id value diverge and
	// a position-aligned boundary no longer implies an id-aligned one. This is only ever called
	// right after InitPartition()/densify() rebuild items with no -1 holes, so items[boundary-1]
	// and items[boundary] below are always real, live ids - never a removed placeholder.
	void avoid_cache_line_split_boundaries()
	{
		if (ids_per_cache_line <= 1 || items.empty())
			return;

		for (size_t k = 1; k + 1 < part_boundaries.size(); ++k)
		{
			int limit = part_boundaries[k + 1];		// don't collide with the next boundary
			int& b = part_boundaries[k];

			while (b < limit && items[b - 1] / ids_per_cache_line == items[b] / ids_per_cache_line)
				++b;
		}
	}

	// Common tail shared by update_part_boundaries()/update_part_boundaries2(): clamp the
	// last boundary to items.size(), then apply avoid_cache_line_split_boundaries().
	void finalize_part_boundaries()
	{
		while (part_boundaries.back() > (int)items.size())
			part_boundaries.pop_back();
		if (part_boundaries.back() != (int)items.size())
			part_boundaries.emplace_back(int(items.size()));

		avoid_cache_line_split_boundaries();
	}

	void update_part_boundaries()
	{
//		update_part_boundaries2();
//		return;

		part_boundaries.clear();
		part_boundaries.reserve(n_parts + 2);
		part_boundaries.emplace_back(0);

		if (n_parts * min_part_size >= (int64_t) items.size())
		{
			for(int i = 1; i < n_parts && part_boundaries.back() < (int) items.size(); ++i)
				part_boundaries.emplace_back(i * min_part_size);
		}
		else
		{
			int64_t N = int64_t(items.size());
			int64_t a = min_part_size;

			for(int64_t n = n_parts; n; --n)
			{
				int64_t b = 2 * N / n - a;
				if (b >= a)
				{
					part_boundaries.emplace_back(part_boundaries.back() + int(b));
					N -= b;
				}
			}
		}

		finalize_part_boundaries();
	}

	void update_part_boundaries2()
	{
		part_boundaries.clear();
		part_boundaries.reserve(n_parts + 2);
		part_boundaries.emplace_back(0);
		if (n_parts * min_part_size >= (int64_t) items.size())
		{
			for (int i = 1; i < n_parts && part_boundaries.back() < (int) items.size(); ++i)
				part_boundaries.emplace_back(i * min_part_size);
		}
		else
		{
			int64_t N = int64_t(items.size());
			int64_t a = min_part_size;
			constexpr double k = 1.5;
			for (int64_t n = n_parts; n; --n)
			{
				int64_t b = int64_t(k * double(N) / double(n)) - a;
				b = std::max<int64_t>(b, a);
				b = std::min<int64_t>(b, N);
				if (b <= 0)
					break;
				part_boundaries.emplace_back(part_boundaries.back() + int(b));
				N -= b;
			}
		}

		finalize_part_boundaries();
	}

	void densify()
	{
		vector<int> new_items;
		new_items.reserve(n_present);

		for (int val : items)
			if (val != -1)
				new_items.push_back(val);

		items = std::move(new_items);

		fill(pos.begin(), pos.end(), -1);
		for (int i = 0; i < n_present; ++i)
			pos[items[i]] = i;

		update_part_boundaries();
	}

public:
	MSTPartitioner(int _n_threads, int _n_parts, int _min_part_size, int _ids_per_cache_line = 1) :
		n_threads(_n_threads), n_parts(_n_parts), min_part_size(_min_part_size), ids_per_cache_line(_ids_per_cache_line)
	{
	}

	void InitPartition(int n_elements)
	{
		n_present = n_elements;

		items.resize(n_elements);
		pos.resize(n_elements);

		for (int i = 0; i < n_elements; ++i) 
		{
			items[i] = i;
			pos[i] = i;
		}

		update_part_boundaries();
	}

	void Remove(int id)
	{
		items[pos[id]] = -1;
		pos[id] = -1;

		--n_present;

		if(n_present * 2 <= (int64_t) items.size())
			densify();
	}

	std::pair<const_iterator, const_iterator> GetPart(int part_id) const
	{
		if (part_id + 1 >= (int)part_boundaries.size())
			return std::make_pair(items.cend(), items.cend());

		return std::make_pair(items.cbegin() + part_boundaries[part_id], items.cbegin() + part_boundaries[part_id + 1]);
	}

	int GetNoParts()
	{
		return int(part_boundaries.size()) - 1;
	}

	bool IsAlmostEmpty()
	{
		return items.size() <= 1;
	}
};

template<typename T>
class CMaxRangeQueries
{
	int n_levels;
	vector<vector<T>> vv_data;

	void prepare(const vector<T>& v_data) {
		size_t n = v_data.size();

		n_levels = 1 + (int)log2(n);

		vv_data.resize(n_levels);

		vv_data[0] = v_data;

		for (int i = 1; i < n_levels; ++i)
		{
			auto& vc = vv_data[i];
			auto& vp = vv_data[i - 1u];

			vc.resize(n - (1ull << i) + 1ull);

			for (uint32_t j = 0; j + (1u << i) - 1 < n; ++j)
				if (vp[j] > vp[j + (1u << (i - 1))])
					vc[j] = vp[j];
				else
					vc[j] = vp[j + (1u << (i - 1))];
		}
	}

public:
	CMaxRangeQueries() {
		n_levels = 0;
	}

	void Init(const vector<T>& v_data) {
		prepare(v_data);
	}

	T MaxElement(int begin, int end) {
		uint32_t lev = (uint32_t)log2(end - begin);

		if (vv_data[lev][begin] > vv_data[lev][end - (1u << lev)])
			return vv_data[lev][begin];
		else
			return vv_data[lev][end - (1u << lev)];
	}
};

template <Distance _distance>
class MSTPrim : public AbstractTreeGenerator {
	using dist_value_t = double;
//	using dist_value_t = uint64_t;

	using dist_t = pair<dist_value_t, uint64_t>;

	// v_distances and the sequence-data buffer below are raw, manually managed buffers
	// (not std::vector / a bump allocator) so prepare_sequences_view() can fill them in
	// parallel, letting each worker thread first-touch - and so physically place, under
	// Linux's NUMA first-touch policy - only the chunk it owns, instead of the whole
	// buffer being faulted into a single NUMA node by this one (calling) thread.
	dist_t* v_distances;
	void* raw_v_distances;

	vector<bool> v_processed;
	bool very_verbose_mode;

	uint64_t gt_thr_L3;
	bool gt_thr_L3_explicit;		// true only if -gt_thr_L3 was given explicitly on the command line

	void* raw_sequence_views;
	CSequenceView* sequence_views;

	void* raw_sequence_data;		// single buffer holding copies of all sequences' symbols
	symbol_t* sequence_data_base;	// 64B-aligned base pointer into raw_sequence_data
	uint64_t total_seq_bytes;		// sum of (64B-aligned) per-sequence data sizes

#if defined(FAMSA_NUMA_REPLICATE_SEQ_DATA) && not (defined(__EMSCRIPTEN__) || defined(__wasi__) || defined(_WIN32))
	// Experimental, opt-in (compile with -DFAMSA_NUMA_REPLICATE_SEQ_DATA): sequence_views
	// and the sequence-data buffer above are read-only for the rest of the run once
	// prepare_sequences_view_*() is done. On machines with several real NUMA nodes,
	// MSTPartitioner's work-stealing (and densify() after every Remove()) quickly
	// decouples "who first-touched this index" from "who processes it now", so a single
	// shared copy ends up serving mostly-remote reads once the run gets going (confirmed
	// with perf c2c: ~75% of LLC misses going to remote DRAM). Replicating that read-only
	// data once per NUMA node - and having each worker read only its own node's copy -
	// removes that remote traffic without touching the partitioner or the algorithm.
	// v_distances is deliberately NOT replicated: it's read-write every round, so
	// replicating it would just relocate the coherency cost instead of removing it.
	//
	// Rank 0 (whichever NUMA node a worker resolves to first) reuses the primary
	// sequence_views/sequence_data_base above - no extra allocation. Ranks 1..N-1 each
	// get their own entry here.
	struct numa_replica_t
	{
		void* raw_sequence_views = nullptr;
		CSequenceView* sequence_views = nullptr;
		void* raw_sequence_data = nullptr;
		symbol_t* sequence_data_base = nullptr;
	};

	vector<numa_replica_t> numa_replicas;	// size() == (number of ranks) - 1; empty if replication isn't in effect this run
	vector<int> numa_node_of_pu;			// OS PU id -> compact rank (0..numa_replicas.size()), default 0 if unknown

	// Looks at the CCDs actually available (and the active_threads cap) and decides how
	// many distinct NUMA-node ranks are worth replicating for. Returns 1 if replication
	// isn't worthwhile (caller should just keep using the primary buffers, as if this
	// feature were compiled out). Fills numa_node_of_pu and allocates (but does not fill)
	// numa_replicas on success.
	int prepare_numa_replicas_alloc(uint64_t total_seq_bytes, int n_seq, int active_threads);

	// Clones sequence_views[lo,hi) and its backing sequence data from the already-built
	// primary buffers into replica r's buffers, fixing up each entry's data pointer to
	// point into replica r's own sequence-data buffer. Safe to call concurrently for
	// disjoint [lo, hi), including concurrently with other replicas' chunks.
	void prepare_numa_replica_chunk(int r, const vector<size_t>& seq_offsets, int lo, int hi);
#endif

	static uint64_t ids_to_uint64(int id1, int id2)
	{
		if (id1 < 0 || id2 < 0)
			return 0u;
		if (id1 > id2)
			return (((uint64_t)id2) << 32) + (uint64_t)id1;
		return (((uint64_t)id1) << 32) + (uint64_t)id2;
	}

	constexpr pair<int, int> uint64_to_id(uint64_t packed_ids) 
	{
		int id1 = (int)(packed_ids >> 32);
		int id2 = (int)(packed_ids & 0xffffffffull);

		if (id1 < id2)
			return make_pair(id1, id2);
		else
			return make_pair(id2, id1);
	}

	struct mst_edge_t {
		int seq_from;
		int seq_to;
		int prim_order;
		dist_value_t dist;

		mst_edge_t(int _seq_from = -1, int _seq_to = -1, int _prim_order = -1, dist_value_t _dist = 0) : seq_from(_seq_from), seq_to(_seq_to), prim_order(_prim_order), dist(_dist) {}

		bool is_less(const mst_edge_t& x, const mst_edge_t& y) const
		{
			if (x.dist != y.dist)
				return x.dist > y.dist;

			return ids_to_uint64(x.seq_from, x.seq_to) > ids_to_uint64(y.seq_from, y.seq_to);
		}

		bool operator<(const mst_edge_t& x) const {
			return is_less(*this, x);
		}

		bool operator>(const mst_edge_t& x) const {
			return is_less(x, *this);
		}

		bool operator==(const mst_edge_t& x) const {
			return !is_less(*this, x) && !is_less(x, *this);
		}
		
		bool operator!=(const mst_edge_t& x) const {
			return is_less(*this, x) || is_less(x, *this);
		}
	};

	struct dend_range_t {
		int id;
		int prim_from;
		int prim_to;

		dend_range_t(int _id, int _prim_from, int _prim_to) : id(_id), prim_from(_prim_from), prim_to(_prim_to) {}
	};

	void mst_to_dendogram(vector<mst_edge_t>& mst_edges, vector<int>& v_prim_orders, tree_structure& tree);

	// Allocates (but does not touch/fill) v_distances, sequence_views and the sequence-data
	// buffer for sequences.size() sequences, and computes the 64B-aligned per-sequence byte
	// offset of each sequence's copy inside that buffer. Returns the buffer's total size
	// (== total_seq_bytes). Touches only seq_offsets (small, O(n_seq)), never the big buffers.
	uint64_t prepare_sequences_view_alloc(std::vector<CSequence*>& sequences, vector<size_t>& seq_offsets);

	// Fills (first-touches) v_distances[lo, hi) and sequence_views[lo, hi), copying the
	// matching sequence data. Called either once for the whole range (single-threaded
	// fallback) or in parallel, once per worker, each with its own disjoint [lo, hi).
	void prepare_sequences_view_chunk(std::vector<CSequence*>& sequences, const vector<size_t>& seq_offsets, int lo, int hi);

	// Single-threaded convenience wrapper around the two methods above.
	void prepare_sequences_view(std::vector<CSequence*>& sequences);

	// true -> spread worker threads across L3 domains/CCDs; false -> pack them into as few
	// as possible. See MSTPrim.cpp for the reasoning.
	bool should_spread_bandwidth(int n_seq, uint64_t total_seq_bytes, int n_used_threads) const;

	// Used only for Distance::indel075_div_lcs. Shared, read-only, fully precomputed
	// pow(indel, 0.75) table covering every indel value this run can ever produce -
	// see the comment on Transform<T,Distance::indel075_div_lcs>'s constructor in
	// AbstractTreeGenerator.hpp for why.
	vector<double> pp_pow075_shared;

	// Sizes and fills pp_pow075_shared to cover every indel value (<= 2 * the longest
	// sequence) this run could ever produce. Single-threaded - the whole table is only
	// a few thousand pow() calls at most, so it's not worth parallelizing.
	void prepare_pow075_table(std::vector<CSequence*>& sequences);

	struct candiate_id_t
	{
		alignas(64) int id;

		candiate_id_t() : id(-1) {};
		candiate_id_t(int _id) : id(_id) {};
		candiate_id_t(const candiate_id_t&) = default;
		candiate_id_t(candiate_id_t&&) = default;
		candiate_id_t& operator=(const candiate_id_t& x) noexcept = default;
		candiate_id_t& operator=(candiate_id_t&& x) noexcept = default;
	};

public:
	MSTPrim(int n_threads, instruction_set_t instruction_set, uint64_t gt_thr_L3, bool gt_thr_L3_explicit) :
		AbstractTreeGenerator(n_threads, instruction_set),
		//		very_verbose_mode(very_verbose_mode),		// FIXME: self-initialization of member 'very_verbose_mode' [-Werror,-Wself-init]
		very_verbose_mode(true),
		gt_thr_L3(gt_thr_L3),
		gt_thr_L3_explicit(gt_thr_L3_explicit)
	{
		v_distances = nullptr;
		raw_v_distances = nullptr;
		sequence_views = nullptr;
		raw_sequence_views = nullptr;
		raw_sequence_data = nullptr;
		sequence_data_base = nullptr;
		total_seq_bytes = 0;
	}

	~MSTPrim()
	{
		if (raw_sequence_views)
			free(raw_sequence_views);
		if (raw_sequence_data)
			free(raw_sequence_data);
		if (raw_v_distances)
			free(raw_v_distances);
#if defined(FAMSA_NUMA_REPLICATE_SEQ_DATA) && not (defined(__EMSCRIPTEN__) || defined(__wasi__) || defined(_WIN32))
		for (auto& r : numa_replicas)
		{
			if (r.raw_sequence_views)
				free(r.raw_sequence_views);
			if (r.raw_sequence_data)
				free(r.raw_sequence_data);
		}
#endif
	}

	void run(std::vector<CSequence*>& sequences, tree_structure& tree) override;

	void run_view(std::vector<CSequence*>& sequences, tree_structure& tree);
};

