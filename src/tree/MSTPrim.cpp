/*
This file is a part of FAMSA software distributed under GNU GPL 3 licence.
The homepage of the FAMSA project is https://github.com/refresh-bio/FAMSA

Authors: Sebastian Deorowicz, Agnieszka Debudaj-Grabysz, Adam Gudys
*/

#include "MSTPrim.h"
#include "AbstractTreeGenerator.hpp"
#include "SingleLinkage.h"

#include "../utils/log.h"
#include "../core/queues.h"

#include <refresh/active_thread_pool/lib/active_thread_pool.h>

#if not (defined(__EMSCRIPTEN__) || defined(__wasi__))
#include <refresh/thread_affinity/lib/thread_affinity.h>
#endif

#if defined(FAMSA_USE_HIERARCHICAL_BARRIER) && (defined(__EMSCRIPTEN__) || defined(__wasi__))
#error "FAMSA_USE_HIERARCHICAL_BARRIER needs thread_affinity_group/cpu_topology, which are not built under wasm/emscripten/wasi - undefine it (in MSTPrim.h) for this target."
#endif

#include "../core/vec_oper.hpp"

#include <algorithm>
#include <atomic>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <random>
#include <thread>
#include <utility>
#include <limits>
#include <functional>

#include <chrono>

#if defined(FAMSA_NUMA_REPLICATE_SEQ_DATA) && not (defined(__EMSCRIPTEN__) || defined(__wasi__) || defined(_WIN32))
#include <map>
#endif

using namespace std;

// *******************************************************************
template <Distance _distance>
void MSTPrim<_distance>::run(std::vector<CSequence*>& sequences, tree_structure& tree)
{
	run_view(sequences, tree);
}

// *******************************************************************
template <Distance _distance>
void MSTPrim<_distance>::run_view(std::vector<CSequence*>& sequences, tree_structure& tree)
{
	if (progressReporter) {
		progressReporter->report(0.0);
	}
	
	int n_seq = (int)sequences.size();
	int c_seq = 0;

	// For very small inputs, spinning up all n_threads workers (thread creation + hwloc
	// pinning bookkeeping under a shared mutex) can cost more than it saves - there just
	// isn't enough work to amortize it. Cap how many workers we actually use so each gets
	// a handful of batches (calculateDistanceRangeSV processes 8 sequences at a time)
	// rather than none.
	int active_threads = std::max(1, std::min(n_threads, n_seq / 16));

	CSequence ref_seq("", "");		// Object just to simplify implementation 

	// Allocate (but don't touch yet) v_distances / sequence_views / the sequence-data
	// buffer, and work out where each sequence's copy will live in the latter.
	vector<size_t> seq_offsets;
	total_seq_bytes = prepare_sequences_view_alloc(sequences, seq_offsets);

	if constexpr (_distance == Distance::indel075_div_lcs)
		prepare_pow075_table(sequences);

	vector<mst_edge_t> mst_edges;
	mst_edges.reserve(n_seq);	// Just to avoid reallocations

	vector<int> v_prim_orders(n_seq, n_seq);

	vector<candiate_id_t> candidates(active_threads, -1);

	vector<thread> workers;				// hwloc is used here

#if not (defined(__EMSCRIPTEN__) || defined(__wasi__))
	bool use_spread_bandwidth = should_spread_bandwidth(n_seq, total_seq_bytes, active_threads);
	
	//	auto ta_group = refresh::thread_affinity_group(refresh::thread_affinity_group::core_preference::prefer_performance, refresh::thread_affinity_group::debug_level::none);
	auto ta_group = refresh::thread_affinity_group(refresh::thread_affinity_group::core_preference::prefer_performance, refresh::thread_affinity_group::debug_level::none,
		use_spread_bandwidth ? refresh::thread_affinity_group::distribution_policy::spread_bandwidth : refresh::thread_affinity_group::distribution_policy::pack_cache_locality);

#ifdef FAMSA_USE_HIERARCHICAL_BARRIER
	// OS PU index -> CCD/L3-domain index (hierarchical_spin_barrier's "group" id), so that
	// each worker below can register itself with the barrier under the same group as every
	// other worker pinned to its own CCD. ccd_info::l3_index is already a compact 0..ccds.size()-1
	// index (see cpu_topology), so it can be used directly as the barrier group id.
	const auto& ccds_for_barrier = refresh::cpu_topology::get_instance().get_ccds();
	int max_pu_for_barrier = -1;
	for (auto& ccd : ccds_for_barrier)
		for (auto& core : ccd.cores)
			for (int pu : core.pu_os_indices)
				max_pu_for_barrier = std::max(max_pu_for_barrier, pu);
	vector<int> pu_to_barrier_group(max_pu_for_barrier + 1, 0);
	for (auto& ccd : ccds_for_barrier)
		for (auto& core : ccd.cores)
			for (int pu : core.pu_os_indices)
				pu_to_barrier_group[pu] = ccd.l3_index;
	int max_barrier_groups = std::max(1, (int)ccds_for_barrier.size());
#endif

#if 0
	// Diagnostic - flip to #if 1 to inspect exactly what topology/PUs the pinning code can
	// see for this run (useful when fewer threads get pinned than expected, e.g. under
	// taskset - shows whether the visible PU count matches active_threads and whether the
	// visible cores are full physical cores or split SMT/HT siblings).
	{
		auto& topo = refresh::cpu_topology::get_instance();
		std::ostringstream dbg;
		int diag_total_pu = 0, diag_total_cores = 0;
		dbg << "[thread_affinity diag] active_threads=" << active_threads
			<< " use_spread_bandwidth=" << use_spread_bandwidth
			<< " ccds.size()=" << topo.get_ccds().size();
		for (auto& ccd : topo.get_ccds())
		{
			dbg << "\n  ccd l3_index=" << ccd.l3_index << " numa_node=" << ccd.numa_node
				<< " l3_size=" << ccd.l3_size << " cores=" << ccd.cores.size();
			for (auto& core : ccd.cores)
			{
				++diag_total_cores;
				dbg << "\n    core logical_id=" << core.logical_id
					<< " eff=" << core.is_efficiency_core << " PUs={";
				for (int pu : core.pu_os_indices) { dbg << pu << ","; ++diag_total_pu; }
				dbg << "}";
			}
		}
		dbg << "\n  TOTAL: cores=" << diag_total_cores << " PUs=" << diag_total_pu;
		LOG_DEBUG << dbg.str() << std::endl;
	}
#endif
#endif

#if defined(FAMSA_NUMA_REPLICATE_SEQ_DATA) && not (defined(__EMSCRIPTEN__) || defined(__wasi__) || defined(_WIN32))
	// Only worth the extra memory/copying when we're actually about to spread threads
	// across NUMA nodes - see prepare_numa_replicas_alloc() for how "worth it" is decided.
	int n_numa_ranks = use_spread_bandwidth ? prepare_numa_replicas_alloc(total_seq_bytes, n_seq, active_threads) : 1;
	vector<int> worker_node_rank(n_numa_ranks > 1 ? active_threads : 0, 0);

#if 0
	// Diagnostic - flip to #if 1 to see whether/how replication kicked in for a run.
	LOG_DEBUG << "[NUMA replicate] use_spread_bandwidth=" << use_spread_bandwidth
		<< " n_numa_ranks=" << n_numa_ranks << " active_threads=" << active_threads
		<< " n_seq=" << n_seq << " total_seq_bytes=" << total_seq_bytes
		<< " (replica bytes each ~" << (total_seq_bytes + (uint64_t)n_seq * sizeof(CSequenceView)) << ")" << std::endl;
#endif
#endif

	// v_distances / sequence_views are filled (first-touched) by the very same worker
	// threads that run the main loop below - each does its own chunk as its first action,
	// then rendezvous on bar before any of them reads the full arrays. That way the pages
	// end up physically placed the way the real computation will access them (instead of
	// being faulted into a single NUMA node by this one thread), without paying for a
	// second, separate batch of thread creation just for the fill.
	int init_chunk = (n_seq + active_threads - 1) / active_threads;
#ifdef FAMSA_USE_HIERARCHICAL_BARRIER
	refresh::threads::utils::hierarchical_spin_barrier<int64_t> bar(active_threads, max_barrier_groups);
#else
	refresh::threads::utils::spin_barrier<int64_t> bar(active_threads);
#endif

	// Last arg: how many ids share a 64B cache line in v_distances[] - see the comment on
	// MSTPartitioner::avoid_cache_line_split_boundaries() for why the partitioner needs this.
	MSTPartitioner mst_partitioner(active_threads, active_threads * 16, 8, (int)(64 / sizeof(dist_t)));

	alignas(64)atomic<uint32_t> part_id{ 0 };

	alignas(64)int cur_seq_id = 0;
	alignas(64)int cur_prim_order = 0;
	alignas(64)int cur_no_parts = 0;

	
	v_prim_orders[cur_seq_id] = cur_prim_order++;

	mst_partitioner.InitPartition(n_seq);

	mst_partitioner.Remove(cur_seq_id);

	ref_seq.length = sequences[cur_seq_id]->length;
	ref_seq.sequence_no = sequences[cur_seq_id]->sequence_no;

	workers.reserve(active_threads);

	cur_no_parts = mst_partitioner.GetNoParts();

	// Padded so the two counters (each written once per thread, right at the end of its
	// run) can't land on the same cache line and cause pointless coherence traffic between
	// otherwise-unrelated threads.
	alignas(64) atomic<uint64_t> global_no_comp_necessary = 0;
	alignas(64) atomic<uint64_t> global_no_comp_useless = 0;

	auto t0 = std::chrono::high_resolution_clock::now();

	for (int i = 0; i < active_threads; ++i)
	{
#if not (defined(__EMSCRIPTEN__) || defined(__wasi__))
		workers.push_back(ta_group.new_thread([&, i] {
#else
		workers.push_back(thread([&, i] {
#endif
#ifdef FAMSA_USE_HIERARCHICAL_BARRIER
			// Register with the barrier under this thread's CCD/L3-domain group before the
			// first rendezvous below - hierarchical_spin_barrier requires every participating
			// thread to register before any of them calls arrive_and_wait(). By this point
			// ta_group.new_thread()'s wrapper has already pinned us (bind_current_thread() runs
			// before this lambda body), so get_current_pu() reports our real, final PU.
			{
				int my_pu = ta_group.get_current_pu();
				int my_group = (my_pu >= 0 && (size_t)my_pu < pu_to_barrier_group.size()) ? pu_to_barrier_group[my_pu] : 0;
				bar.register_thread(my_group);
			}
#endif

			// First action: first-touch this thread's slice of v_distances / sequence_views
			// (see the comment above init_chunk), then wait for every other worker to finish
			// its own slice before any of us reads the full arrays below.
			{
				int lo = std::min(i * init_chunk, n_seq);
				int hi = std::min(lo + init_chunk, n_seq);

				if (lo < hi)
					prepare_sequences_view_chunk(sequences, seq_offsets, lo, hi);
			}

#if defined(FAMSA_NUMA_REPLICATE_SEQ_DATA) && not (defined(__EMSCRIPTEN__) || defined(__wasi__) || defined(_WIN32))
			// Which NUMA-node rank did this worker actually land on? Recorded now (own slot,
			// no race) so that after the barrier below every worker can see the full mapping
			// and work out its rank/size within its own node's group.
			int my_node_rank = 0;
			if (n_numa_ranks > 1)
			{
				// Use the same portable PU lookup as the hierarchical-barrier registration
				// above (ta_group.get_current_pu()) instead of the Linux-only sched_getcpu();
				// this thread is already pinned by ta_group.new_thread()'s wrapper by this
				// point, so this returns our real, final PU on every platform ta_group
				// supports (including macOS, where raw sched_getcpu() doesn't exist).
				int my_pu = ta_group.get_current_pu();
				if (my_pu >= 0 && (size_t)my_pu < numa_node_of_pu.size())
					my_node_rank = numa_node_of_pu[my_pu];
				worker_node_rank[i] = my_node_rank;
			}
#endif

			bar.arrive_and_wait();

#if defined(FAMSA_NUMA_REPLICATE_SEQ_DATA) && not (defined(__EMSCRIPTEN__) || defined(__wasi__) || defined(_WIN32))
			// Second, NUMA-replication-only rendezvous: every worker whose rank isn't 0 fills
			// its own share of its node's full replica (split evenly across the workers that
			// share that rank), then everyone waits here so no one reads a replica before it's
			// completely filled.
			CSequenceView* my_sv = sequence_views;
			if (n_numa_ranks > 1)
			{
				if (my_node_rank != 0)
				{
					int group_rank = 0, group_size = 0;
					for (int j = 0; j < active_threads; ++j)
						if (worker_node_rank[j] == my_node_rank)
						{
							if (j == i)
								group_rank = group_size;
							++group_size;
						}

					int rep_chunk = (n_seq + group_size - 1) / group_size;
					int rlo = std::min(group_rank * rep_chunk, n_seq);
					int rhi = std::min(rlo + rep_chunk, n_seq);

					if (rlo < rhi)
						prepare_numa_replica_chunk(my_node_rank - 1, seq_offsets, rlo, rhi);

					my_sv = numa_replicas[my_node_rank - 1].sequence_views;
				}

				bar.arrive_and_wait();
			}
#endif

			auto id_worker = i;

			auto my_lcs = SIMDFunctions::instance().get_lcs_bp_class(NO_SYMBOLS, NO_VALID_AMINOACIDS);
			my_lcs->set_reference((char*)sequences[cur_seq_id]->data, sequences[cur_seq_id]->length);

			Transform<double, _distance> transform = [&]() {
				if constexpr (_distance == Distance::indel075_div_lcs)
					return Transform<double, _distance>(&pp_pow075_shared);
				else
					return Transform<double, _distance>();
			}();

			uint64_t no_comp_necessary = 0;
			uint64_t no_comp_useless = 0;

#if defined(FAMSA_NUMA_REPLICATE_SEQ_DATA) && not (defined(__EMSCRIPTEN__) || defined(__wasi__) || defined(_WIN32))
			auto sv = my_sv;
#else
			auto sv = sequence_views;
#endif
			auto v_distances_data = v_distances;

			vector<dist_value_t> part_dist;

			int& candidate_worker = candidates[id_worker].id;

			vector<int> ids_sub_range;
			vector<int> ids_sub_range_omitted;
			vector<int> ids_sub_range_remaining;

			int seq_id = cur_seq_id;
			int no_parts = cur_no_parts;

			while (true)
			{
				int loc_part_id = part_id++;

				if (loc_part_id >= no_parts && ids_sub_range_remaining.empty())
				{
					if (seq_id < 0)
						break;

					bar.arrive_and_wait([&]
						{
							int best_candidate_id = -1;
							for (int j = 0; j < active_threads; ++j)
								if (best_candidate_id == -1)
									best_candidate_id = candidates[j].id;
								else if (candidates[j].id != -1)
								{
									if (v_distances_data[candidates[j].id] < v_distances_data[best_candidate_id])
										best_candidate_id = candidates[j].id;
								}

							fill_n(candidates.begin(), active_threads, -1);

							auto pids = uint64_to_id(~v_distances[best_candidate_id].second);

							mst_edges.emplace_back(pids.first, pids.second, cur_prim_order, -v_distances[best_candidate_id].first);	// We use MaxRangeQueries so change here to negative value

							if (v_prim_orders[pids.first] == n_seq)
								v_prim_orders[pids.first] = cur_prim_order++;
							else
								v_prim_orders[pids.second] = cur_prim_order++;

							bool show_log = false;

							if (!mst_partitioner.IsAlmostEmpty()) [[likely]]
							{
								cur_seq_id = best_candidate_id;
								part_id = 0;

								mst_partitioner.Remove(cur_seq_id);

								cur_no_parts = mst_partitioner.GetNoParts();

								ref_seq.length = sequences[cur_seq_id]->length;
								ref_seq.sequence_no = sequences[cur_seq_id]->sequence_no;

								auto t1 = std::chrono::high_resolution_clock::now();
								auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();

								++c_seq;

								if (elapsed > 100)
								{
									show_log = true;
									t0 = t1;
								}

//								if (++c_seq % 100 == 0)
//									show_log = true;
							}
							else
							{
								++c_seq;
								show_log = true;

								cur_seq_id = -1;
								part_id = no_parts;
							}

							if (show_log)
							{
								if (progressReporter) {
									double _pct1s = 100.0 * ((double)c_seq * (2 * n_seq - c_seq + 1) / 2) / ((double)n_seq * (n_seq + 1) / 2);
									progressReporter->report(_pct1s);
								}
							}
						});

					if (cur_seq_id != -1)
						my_lcs->set_reference((char*)sequences[cur_seq_id]->data, sequences[cur_seq_id]->length);

					seq_id = cur_seq_id;
					no_parts = cur_no_parts;

					continue;
				}

				auto ids_range = mst_partitioner.GetPart(loc_part_id);

				ids_sub_range.assign(ids_sub_range_remaining.begin(), ids_sub_range_remaining.end());			// avoid std::move() to stop frequent reallocations

				double theoretical_best_possible_dist = 0;
				uint32_t prev_seq_len = 0;

				for (auto it = ids_range.first; it != ids_range.second; ++it)
					if (*it >= 0)
					{
						if (sv[*it].length != prev_seq_len) [[unlikely]]
						{
							theoretical_best_possible_dist = transform(std::min(ref_seq.length, sv[*it].length), ref_seq.length, sv[*it].length);
							prev_seq_len = sv[*it].length;
						}
						//						double theoretical_best_possible_dist = v_dist_estim_ref[sequences[*it]->length];

						if (theoretical_best_possible_dist <= v_distances_data[*it].first) [[likely]]
							ids_sub_range.push_back(*it);
						else
							ids_sub_range_omitted.push_back(*it);
					}

				size_t batch_size = (loc_part_id < no_parts) ? (ids_sub_range.size() / 8 * 8) : ids_sub_range.size();

				ids_sub_range_remaining.assign(ids_sub_range.begin() + batch_size, ids_sub_range.end());
				ids_sub_range.resize(batch_size);

				if (!ids_sub_range.empty()) [[likely]]
				{
					part_dist.resize(distance(ids_sub_range.begin(), ids_sub_range.end()));

					calculateDistanceRangeSV<CSequence, CSequenceView, dist_value_t, vector<int>::iterator, decltype(transform)>(
						transform,
						ref_seq,
						sv,
						make_pair(ids_sub_range.begin(), ids_sub_range.end()),
						part_dist.data(),
						my_lcs.get()
					);

					no_comp_necessary += (uint64_t)ids_sub_range.size();

					int best_id = ids_sub_range.front();
					dist_t best_dist = v_distances_data[best_id];

					auto p_part_dist = part_dist.begin();
					for (auto p_id = ids_sub_range.begin(); p_id != ids_sub_range.end(); ++p_id, ++p_part_dist)
					{
						if (*p_part_dist <= v_distances_data[*p_id].first) [[unlikely]]
						{
							//							dist_t s{ *p_part_dist, ~ids_to_uint64(seq_id, *p_id) };
							dist_t s{ *p_part_dist, ~ids_to_uint64(seq_id, *p_id) };

							if (s < v_distances_data[*p_id])
								v_distances_data[*p_id] = s;
						}

						if (v_distances_data[*p_id] < best_dist) [[unlikely]]
						{
							best_id = *p_id;
							best_dist = v_distances_data[best_id];
						}
					}

					if (candidate_worker == -1 || best_dist < v_distances_data[candidate_worker]) [[unlikely]]
						candidate_worker = best_id;
				}

				if (!ids_sub_range_omitted.empty())
				{
					no_comp_useless += (uint64_t)ids_sub_range_omitted.size();

					int best_id = ids_sub_range_omitted.front();
					dist_t best_dist = v_distances_data[best_id];

					for (auto p_id = ids_sub_range_omitted.begin() + 1; p_id != ids_sub_range_omitted.end(); ++p_id)
						if (v_distances_data[*p_id] < best_dist) [[unlikely]]
						{
							best_id = *p_id;
							best_dist = v_distances_data[best_id];
						}

					ids_sub_range_omitted.clear();

					if (candidate_worker == -1 || best_dist < v_distances_data[candidate_worker]) [[unlikely]]
						candidate_worker = best_id;
				}
			}

			global_no_comp_necessary += no_comp_necessary;
			global_no_comp_useless += no_comp_useless;
			}));
	}

	uint32_t no_pinned_successfully = 0;
	uint32_t no_pinned_failed = 0;

#if not (defined(__EMSCRIPTEN__) || defined(__wasi__))
	ta_group.get_pin_statistics(no_pinned_successfully, no_pinned_failed);

	if(no_pinned_failed > 0)
		LOG_NORMAL << "Warning: FAMSA uses thread to core assignment: " << no_pinned_failed << " cannot be asigned, likely due to OS restrictions (e.g., taskset) or insufficient cores for the number of threads. The performance may be degraded." << std::endl;
#endif

	for (auto& t : workers)
		t.join();

	workers.clear();

	if (progressReporter) {
		progressReporter->report(100.0);
	}

	LOG_DEBUG << "\nNo. comp. necessary: " << global_no_comp_necessary.load() << std::endl
		<< "No. comp. useless  : " << global_no_comp_useless.load() << std::endl
		<< "Potential gain     : " << 100.0 * ((double)global_no_comp_useless.load() / (global_no_comp_necessary.load() + global_no_comp_useless.load())) << "%" << std::endl;

	mst_to_dendogram(mst_edges, v_prim_orders, tree);
}

// *******************************************************************
template <Distance _distance>
void MSTPrim<_distance>::mst_to_dendogram(vector<mst_edge_t>& mst_edges, vector<int>& v_prim_orders, tree_structure& tree)
{
	vector<int> v_rev_prim_orders(v_prim_orders.size());

	mst_edges.emplace(mst_edges.begin(), 0, 0, 0, 0);

	for (int i = 0; i < (int) v_prim_orders.size(); ++i)
		v_rev_prim_orders[v_prim_orders[i]] = i;

	int n_seq = (int)mst_edges.size();

	tree.resize(n_seq * 2 - 1);

	queue<dend_range_t> q_ranges;
	int cur_id = 2 * n_seq - 2;

	q_ranges.emplace(cur_id--, 0, n_seq);

	CMaxRangeQueries<MSTPrim::mst_edge_t> mrq;
	mrq.Init(mst_edges);

	while (!q_ranges.empty())
	{
		auto r = q_ranges.front();
		q_ranges.pop();

		auto p = mrq.MaxElement(r.prim_from + 1, r.prim_to);
		int prim_split = p.prim_order;

		int id_left, id_right;
		 
		if (r.prim_from + 1 == prim_split)
			id_left = v_rev_prim_orders[r.prim_from];
		else
		{
			id_left = cur_id--;
			q_ranges.emplace(id_left, min(r.prim_from, prim_split), max(r.prim_from, prim_split));
		}

		if (prim_split + 1 == r.prim_to)
			id_right = v_rev_prim_orders[prim_split];
		else
		{
			id_right = cur_id--;
			q_ranges.emplace(id_right, min(prim_split, r.prim_to), max(prim_split, r.prim_to));
		}

		tree[r.id] = make_pair(id_left, id_right);
	}
}

// *******************************************************************
// Allocates v_distances, sequence_views and the sequence-data buffer for
// sequences.size() sequences, and computes seq_offsets - the 64B-aligned
// byte offset of each sequence's copy inside the (not yet filled) data
// buffer. Only mallocs and works out sizes/offsets; the big buffers
// themselves are left untouched so prepare_sequences_view_chunk() can
// first-touch them later, in parallel. Returns the data buffer's total
// size in bytes (also stored by the caller as total_seq_bytes).
template <Distance _distance>
uint64_t MSTPrim<_distance>::prepare_sequences_view_alloc(std::vector<CSequence*>& sequences, vector<size_t>& seq_offsets)
{
	int n_seq = (int)sequences.size();

	if (raw_sequence_views)
	{
		free(raw_sequence_views);
		raw_sequence_views = nullptr;
	}
	if (raw_sequence_data)
	{
		free(raw_sequence_data);
		raw_sequence_data = nullptr;
	}
	if (raw_v_distances)
	{
		free(raw_v_distances);
		raw_v_distances = nullptr;
	}

	size_t size_sequence_views = (size_t)n_seq * sizeof(CSequenceView);
	size_t raw_size_sequence_views = size_sequence_views + 64;
	auto p_views = raw_sequence_views = malloc(raw_size_sequence_views);
	sequence_views = (CSequenceView*) my_align(64, size_sequence_views, p_views, raw_size_sequence_views);

	size_t size_v_distances = (size_t)n_seq * sizeof(dist_t);
	size_t raw_size_v_distances = size_v_distances + 64;
	auto p_dist = raw_v_distances = malloc(raw_size_v_distances);
	v_distances = (dist_t*) my_align(64, size_v_distances, p_dist, raw_size_v_distances);

	seq_offsets.assign((size_t)n_seq + 1, 0);
	for (int i = 0; i < n_seq; ++i)
		seq_offsets[i + 1] = seq_offsets[i] + (sequences[i]->data_size + 63) / 64 * 64;

	uint64_t total_bytes = (uint64_t)seq_offsets[n_seq];

	size_t raw_size_sequence_data = (size_t)total_bytes + 64;
	auto p_data = raw_sequence_data = malloc(raw_size_sequence_data);
	sequence_data_base = (symbol_t*) my_align(64, (size_t)total_bytes, p_data, raw_size_sequence_data);

	return total_bytes;
}

// *******************************************************************
// Fills (first-touches) v_distances[lo, hi) and sequence_views[lo, hi),
// copying the corresponding sequences' data into their slot of the
// shared buffer (as computed by prepare_sequences_view_alloc()). Safe
// to call concurrently for disjoint, non-overlapping [lo, hi) ranges.
template <Distance _distance>
void MSTPrim<_distance>::prepare_sequences_view_chunk(std::vector<CSequence*>& sequences, const vector<size_t>& seq_offsets, int lo, int hi)
{
	for (int i = lo; i < hi; ++i)
	{
		sequence_views[i].length = sequences[i]->length;

		symbol_t* p = sequence_data_base + seq_offsets[i];
		memcpy(p, sequences[i]->data, sequences[i]->data_size);

		sequence_views[i].data = p;

		v_distances[i] = dist_t{ std::numeric_limits<dist_value_t>::max(), 0 };
	}
}

// *******************************************************************
// Single-threaded convenience wrapper around the two methods above -
// used where parallel, affinity-aware initialization isn't available
// or worthwhile (e.g. the WASM build).
template <Distance _distance>
void MSTPrim<_distance>::prepare_sequences_view(std::vector<CSequence*>& sequences)
{
	vector<size_t> seq_offsets;
	total_seq_bytes = prepare_sequences_view_alloc(sequences, seq_offsets);
	prepare_sequences_view_chunk(sequences, seq_offsets, 0, (int)sequences.size());
}

#if defined(FAMSA_NUMA_REPLICATE_SEQ_DATA) && not (defined(__EMSCRIPTEN__) || defined(__wasi__) || defined(_WIN32))
// *******************************************************************
// Decides how many NUMA-node ranks are worth replicating sequence_views/sequence data
// for (see the comment on numa_replicas in MSTPrim.h), and allocates (but does not
// fill) that many. Returns 1 - meaning "don't bother, keep using the primary buffers" -
// whenever the machine looks like it has at most one real NUMA node, or whenever
// active_threads is too small to spread across more than one anyway.
template <Distance _distance>
int MSTPrim<_distance>::prepare_numa_replicas_alloc(uint64_t total_seq_bytes, int n_seq, int active_threads)
{
	for (auto& r : numa_replicas)
	{
		if (r.raw_sequence_views)
			free(r.raw_sequence_views);
		if (r.raw_sequence_data)
			free(r.raw_sequence_data);
	}
	numa_replicas.clear();
	numa_node_of_pu.clear();

	const auto& ccds = refresh::cpu_topology::get_instance().get_ccds();

#if 0
	// Diagnostic - flip to #if 1 to dump per-CCD numa_node/l3_size as seen by hwloc.
	{
		std::ostringstream dbg;
		dbg << "[NUMA replicate] ccds.size()=" << ccds.size();
		for (size_t k = 0; k < ccds.size(); ++k)
			dbg << " | ccd[" << k << "].l3_index=" << ccds[k].l3_index
				<< " numa_node=" << ccds[k].numa_node
				<< " l3_size=" << ccds[k].l3_size
				<< " cores=" << ccds[k].cores.size();
		LOG_DEBUG << dbg.str() << std::endl;
	}
#endif

	// Assign each distinct real (>= 0) NUMA node id seen among the CCDs a compact rank,
	// in the order encountered. Rank 0 is not special beyond that ordering - it just
	// happens to be the one that reuses the primary buffers instead of getting an entry
	// in numa_replicas.
	map<int, int> node_to_rank;
	int max_pu = -1;
	for (auto& ccd : ccds)
	{
		if (ccd.numa_node < 0)
			continue;
		if (node_to_rank.find(ccd.numa_node) == node_to_rank.end())
			node_to_rank[ccd.numa_node] = (int)node_to_rank.size();
		for (auto& core : ccd.cores)
			for (int pu : core.pu_os_indices)
				max_pu = std::max(max_pu, pu);
	}

	int n_nodes = (int)node_to_rank.size();
	int effective_n_nodes = std::min(n_nodes, std::max(1, active_threads));

	if (effective_n_nodes <= 1 || max_pu < 0)
		return 1;		// nothing worth replicating - caller keeps using the primary buffers

	numa_node_of_pu.assign((size_t)max_pu + 1, 0);
	for (auto& ccd : ccds)
	{
		if (ccd.numa_node < 0)
			continue;
		int rank = node_to_rank[ccd.numa_node];
		if (rank >= effective_n_nodes)
			continue;		// dropped to respect the active_threads cap - its PUs default to rank 0 (primary)
		for (auto& core : ccd.cores)
			for (int pu : core.pu_os_indices)
				if (pu >= 0 && (size_t)pu < numa_node_of_pu.size())
					numa_node_of_pu[pu] = rank;
	}

	numa_replicas.resize(effective_n_nodes - 1);
	for (auto& r : numa_replicas)
	{
		size_t size_sequence_views = (size_t)n_seq * sizeof(CSequenceView);
		size_t raw_size_sequence_views = size_sequence_views + 64;
		r.raw_sequence_views = malloc(raw_size_sequence_views);
		r.sequence_views = (CSequenceView*) my_align(64, size_sequence_views, r.raw_sequence_views, raw_size_sequence_views);

		size_t raw_size_sequence_data = (size_t)total_seq_bytes + 64;
		r.raw_sequence_data = malloc(raw_size_sequence_data);
		r.sequence_data_base = (symbol_t*) my_align(64, (size_t)total_seq_bytes, r.raw_sequence_data, raw_size_sequence_data);
	}

	return effective_n_nodes;
}

// *******************************************************************
// Clones sequence_views[lo,hi) and its backing sequence data out of the already-built
// primary buffers into replica r's buffers, re-pointing each cloned entry's .data at
// replica r's own sequence-data buffer (same offsets, since both buffers are laid out
// identically per seq_offsets). Safe to call concurrently for disjoint [lo, hi).
template <Distance _distance>
void MSTPrim<_distance>::prepare_numa_replica_chunk(int r, const vector<size_t>& seq_offsets, int lo, int hi)
{
	auto& rep = numa_replicas[r];

	for (int i = lo; i < hi; ++i)
	{
		size_t off = seq_offsets[i];
		size_t slot_size = seq_offsets[i + 1] - off;

		rep.sequence_views[i].length = sequence_views[i].length;

		symbol_t* p = rep.sequence_data_base + off;
		memcpy(p, sequence_data_base + off, slot_size);

		rep.sequence_views[i].data = p;
	}
}
#endif

// *******************************************************************
// Decides whether guide-tree worker threads should be spread across L3
// domains (CCDs) or packed into as few of them as possible.
//
// This computation is memory-bound rather than compute-bound - even more
// so for short input sequences, where there is little bit-parallel LCS
// work per byte of sequence/distance data touched - and every Prim round
// scans a large fraction of v_distances, sequence_views and the raw
// sequence data (their combined size is estimated below as
// working_set_bytes). If that working set doesn't fit in the L3 capacity
// that packing would make available, packing just means thrashing L3 and
// queuing on a handful of memory controllers/Infinity Fabric links, and
// spreading the same threads across more CCDs measurably helps instead
// (observed ~90s packed vs. ~55s spread on a 400k-sequence input on a
// 96-core / many-CCD machine).
// *******************************************************************
// Used only for Distance::indel075_div_lcs - see the comment on
// Transform<T,Distance::indel075_div_lcs>'s constructor in AbstractTreeGenerator.hpp.
// Sizes and fills pp_pow075_shared to cover every indel value this run could ever
// produce (indel = len1+len2-2*lcs <= len1+len2 <= 2 * the longest sequence), so
// every worker thread can share one fully-precomputed table instead of each building
// (and, worse, redundantly extending on demand mid-loop via pow()) its own copy.
template <Distance _distance>
void MSTPrim<_distance>::prepare_pow075_table(std::vector<CSequence*>& sequences)
{
	uint32_t max_length = 0;
	for (auto* seq : sequences)
		max_length = std::max(max_length, seq->length);

	uint32_t max_indel = 2 * max_length;

	pp_pow075_shared.resize((size_t)max_indel + 1);
	for (uint32_t i = 0; i <= max_indel; ++i)
		pp_pow075_shared[i] = pow((double)i, 0.75);
}

template <Distance _distance>
bool MSTPrim<_distance>::should_spread_bandwidth(int n_seq, uint64_t total_seq_bytes, int n_used_threads) const
{
#if defined(__EMSCRIPTEN__) || defined(__wasi__)
	return false;
#else
	// Explicit user override (-gt_thr_L3 on the command line): keep the original,
	// purely sequence-count based decision for full backward compatibility with
	// existing tuning workflows.

	LOG_DEBUG << "   *** should_spread_bandwidth: n_seq=" << n_seq << " total_seq_bytes=" << total_seq_bytes << " n_used_threads=" << n_used_threads << endl;

	if (gt_thr_L3_explicit)
		return (uint64_t)n_seq > gt_thr_L3;

	const auto& ccds = refresh::cpu_topology::get_instance().get_ccds();

	if (ccds.size() <= 1)
	{
		LOG_DEBUG << "   *** should_spread_bandwidth: only one CCD, so packing is fine" << endl;
		return false;		// nothing to spread across
	}

	size_t max_cores_per_ccd = 1;
	uint64_t l3_per_ccd = (uint64_t)-1;		// smallest L3 seen, to stay conservative

	for (auto& ccd : ccds)
	{
		max_cores_per_ccd = std::max(max_cores_per_ccd, ccd.cores.size());
		if (ccd.l3_size > 0)
			l3_per_ccd = std::min(l3_per_ccd, (uint64_t)ccd.l3_size);
	}

	if (l3_per_ccd == (uint64_t)-1)
	{
		LOG_DEBUG << "   *** should_spread_bandwidth: no CCD has a valid L3 size, so packing is fine" << endl;
		return false;		// topology detection failed - fall back to packing
	}

	int n_ccds_needed = (int)(((uint64_t)n_used_threads + max_cores_per_ccd - 1) / max_cores_per_ccd);
	n_ccds_needed = std::min<int>(n_ccds_needed, (int)ccds.size());

	uint64_t combined_l3_if_packed = (uint64_t)n_ccds_needed * l3_per_ccd;

	uint64_t working_set_bytes = (uint64_t)n_seq * (uint64_t)(sizeof(dist_t) + sizeof(CSequenceView)) + total_seq_bytes;

	// Only a fraction of the packed L3 is realistically usable for this one working
	// set (other allocations, code, OS activity, ...) - leave headroom.
	const uint64_t usable_pct = 75;

	LOG_DEBUG << "   *** should_spread_bandwidth: n_ccds_needed=" << n_ccds_needed
		<< " combined_l3_if_packed=" << combined_l3_if_packed
		<< " working_set_bytes=" << working_set_bytes
		<< " usable_pct=" << usable_pct
		<< endl;

	return working_set_bytes * 100 > combined_l3_if_packed * usable_pct;
#endif
}

// *******************************************************************
// Explicit template specializations for specified distance measures

template class MSTPrim<Distance::indel_div_lcs>;
template class MSTPrim<Distance::indel075_div_lcs>;

// EOF
