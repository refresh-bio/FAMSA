#include "DistanceCalculator.h"
#include "AbstractTreeGenerator.hpp"
#include "SingleLinkage.h"

#include "../utils/conversion.h"
#include "SingleLinkageQueue.h"

#include <thread>

#if not (defined(__EMSCRIPTEN__) || defined(__wasi__))
#include <refresh/thread_affinity/lib/thread_affinity.h>
#endif

// *******************************************************************
template <Distance _distance>
bool DistanceCalculator<_distance>::should_spread_bandwidth(int n_seq, uint64_t total_seq_bytes, int n_used_threads) const
{
#if defined(__EMSCRIPTEN__) || defined(__wasi__)
	return false;
#else
	// Explicit user override (-gt_thr_L3 on the command line): keep the original,
	// purely sequence-count based decision for full backward compatibility with
	// existing tuning workflows.
//	if (gt_thr_L3_explicit)
//		return (uint64_t)n_seq > gt_thr_L3;

	const auto& ccds = refresh::cpu_topology::get_instance().get_ccds();

	if (ccds.size() <= 1)
		return false;		// nothing to spread across

	size_t max_cores_per_ccd = 1;
	uint64_t l3_per_ccd = (uint64_t)-1;		// smallest L3 seen, to stay conservative

	for (auto& ccd : ccds)
	{
		max_cores_per_ccd = std::max(max_cores_per_ccd, ccd.cores.size());
		if (ccd.l3_size > 0)
			l3_per_ccd = std::min(l3_per_ccd, (uint64_t)ccd.l3_size);
	}

	if (l3_per_ccd == (uint64_t)-1)
		return false;		// topology detection failed - fall back to packing

	int n_ccds_needed = (int)(((uint64_t)n_used_threads + max_cores_per_ccd - 1) / max_cores_per_ccd);
	n_ccds_needed = std::min<int>(n_ccds_needed, (int)ccds.size());

	uint64_t combined_l3_if_packed = (uint64_t)n_ccds_needed * l3_per_ccd;

	uint64_t working_set_bytes = (uint64_t)n_seq * (uint64_t)(16 + sizeof(CSequenceView)) + total_seq_bytes;

	// Only a fraction of the packed L3 is realistically usable for this one working
	// set (other allocations, code, OS activity, ...) - leave headroom.
	const uint64_t usable_pct = 75;

	return working_set_bytes * 100 > combined_l3_if_packed * usable_pct;
#endif
}

// *******************************************************************
template <Distance _distance>
void DistanceCalculator<_distance>::run(std::vector<CSequence*>& sequences, tree_structure& tree) {
	
	std::ofstream ofs(out_file);
	// put header line only when full matrix is needed
	if (generate_square_matrix) {
		for (const auto seq : sequences) {
			ofs << ',' << seq->id.c_str() + 1;
		}
		ofs << endl;
	}

	//
	int n_seqs = (int)sequences.size();
	CSingleLinkageQueue<float> queue(&sequences, (uint32_t) sequences.size(), n_threads * 8);

	size_t n_active_threads = std::min<size_t>(n_threads, n_seqs);
	if (n_active_threads > 1)
		--n_active_threads;

#if not (defined(__EMSCRIPTEN__) || defined(__wasi__))
	size_t total_seq_bytes = 0;
	for (const auto seq : sequences)
		total_seq_bytes += seq->length;

	size_t n_seq = sequences.size();

	bool use_spread_bandwidth = should_spread_bandwidth(n_seq, total_seq_bytes, n_active_threads);

	auto ta_group = refresh::thread_affinity_group(refresh::thread_affinity_group::core_preference::prefer_performance, refresh::thread_affinity_group::debug_level::none,
		use_spread_bandwidth ? refresh::thread_affinity_group::distribution_policy::spread_bandwidth : refresh::thread_affinity_group::distribution_policy::pack_cache_locality);
#endif

	std::vector<std::thread> workers;

	workers.reserve(n_active_threads);					// hwloc is used here

	// run workers
	for (int tid = 0; tid < (int) n_active_threads; ++tid) {
#if not (defined(__EMSCRIPTEN__) || defined(__wasi__))
		workers.push_back(ta_group.new_thread([&queue, this] {
#else
		workers.push_back(thread([&queue, this] {
#endif
			auto my_lcs = SIMDFunctions::instance().get_lcs_bp_class(NO_SYMBOLS, NO_VALID_AMINOACIDS);

			int row_id;
			std::vector<CSequence*>* sequences;
			vector<float>* dist_vector;
			vector<float> loc_dist_vector;

			if (calculate_pid) {
				Transform<float, Distance::pairwise_identity> transform;

				while (queue.GetTask(row_id, sequences, dist_vector)) {
					loc_dist_vector.resize(dist_vector->size());
					int to_calculate = generate_square_matrix ? (int)sequences->size() : row_id;

					calculateDistanceVector<CSequence*, float, decltype(transform)>(
						transform,
						(*sequences)[row_id],
						sequences->data(),
						to_calculate,
						loc_dist_vector.data(),
						my_lcs.get());

					swap(*dist_vector, loc_dist_vector);

					queue.RegisterSolution(row_id);
				}
			}
			else {
				Transform<double, _distance> transform;

				while (queue.GetTask(row_id, sequences, dist_vector)) {
					loc_dist_vector.resize(dist_vector->size());
					int to_calculate = generate_square_matrix ? (int)sequences->size() : row_id;

					calculateDistanceVector<CSequence*, float, decltype(transform)>(
						transform,
						(*sequences)[row_id],
						sequences->data(),
						to_calculate,
						loc_dist_vector.data(),
						my_lcs.get());

					swap(*dist_vector, loc_dist_vector);

					queue.RegisterSolution(row_id);
				}
			}
		
		}));
	}

	char* out_row = new char[10000 + sequences.size() * 100];
	char *ptr = out_row;

	// Gather results in one thread
	for (int row_id = 0; row_id < n_seqs; ++row_id) {

		vector<float>* dist_vector;

		queue.GetSolution(row_id, dist_vector);

		ptr = out_row;
		ptr += sprintf(ptr, "%s,", sequences[row_id]->id.c_str() + 1);

		if (generate_square_matrix) {
			ptr += num2str(dist_vector->data(), dist_vector->size(), ',', ptr);
		}
		else {
			ptr += num2str(dist_vector->data(), row_id, ',', ptr);
		}

		queue.ReleaseSolution(row_id);

		--ptr; 
		*ptr++ = '\n';
		ofs.write(out_row, ptr - out_row);
	}

	delete[] out_row;

	// make sure all threads have finished
	for (auto &w : workers) {
		w.join();
	}
}

// *******************************************************************
// Explicit template specializations for specified distance measures

template class DistanceCalculator<Distance::indel_div_lcs>;
template class DistanceCalculator<Distance::indel075_div_lcs>;
