/*
This file is a part of FAMSA software distributed under GNU GPL 3 licence.
The homepage of the FAMSA project is https://github.com/refresh-bio/FAMSA

Authors: Sebastian Deorowicz, Agnieszka Debudaj-Grabysz, Adam Gudys

*/
#include "FastTree.h"
#include "AbstractTreeGenerator.hpp"
#include "../utils/deterministic_random.h"
#include "../utils/log.h"
#include "../core/queues.h"

#include <algorithm>
#include <random>
#include <numeric>
#include <thread>
#include <chrono>

#include <refresh/hash_tables/lib/hash_functions.h>



// *******************************************************************
template <Distance _distance>
FastTree<_distance>::FastTree(
	int n_threads,
	instruction_set_t instruction_set,
	std::shared_ptr<IPartialGenerator> partialGenerator, 
	int numSeeds, 
	int sampleSize,
	int numEvaluations,
	int threshold,
	std::shared_ptr<IClustering> clustering)
	: 
		AbstractTreeGenerator(n_threads, instruction_set),
		partialGenerator(partialGenerator),
		numSeeds(numSeeds),
		sampleSize(std::max(sampleSize, numSeeds)), // sample cannot be smaller than numSeeds
		numEvaluations(numEvaluations),
		threshold(std::max(threshold, numSeeds)), // threshold cannot be smaller than numSeeds
		clustering(clustering)
{
	
}


// *******************************************************************
template <Distance _distance>
void FastTree<_distance>::run(std::vector<CSequence*>& sequences, tree_structure& tree)
{
	if (progressReporter) {
		progressReporter->report(0.0);
	}

	tree_structure local_tree;
	doStep(sequences, local_tree, tree.size(), true, 0, 1.0);
	tree.insert(tree.end(), local_tree.begin(), local_tree.end());
	
	if (progressReporter) {
		progressReporter->report(100.0);
	}
}


// *******************************************************************
template <Distance _distance>
void FastTree<_distance>::doStep(
	std::vector<CSequence*>& sequences, 
	tree_structure& tree, 
	int previousTop, 
	bool parallel, 
	int depth,
	double workloadFraction)
{
	int n_seqs = (int)sequences.size();
	
	if ((!clustering && n_seqs > numSeeds) || (clustering && n_seqs > threshold)) {

		int* seed_ids = nullptr;
		int* assignments = nullptr;
		float best_cost = std::numeric_limits<float>::max();
		int best_eval = -1;
		int n_seeds = -1;

		if (false) {
			// multithreaded evaluation
			std::vector<int*> v_seed_ids(numEvaluations);
			std::vector<int*> v_assignments(numEvaluations);
			std::vector<int> v_n_seeds(numEvaluations);
			std::vector<float> costs(numEvaluations);

			std::vector<std::thread> workers(numEvaluations);
			
			for (int eval = 0; eval < numEvaluations; ++eval) {
				workers[eval] = std::thread([this, &sequences, eval, &v_n_seeds, &v_seed_ids, &v_assignments, &costs, &workloadFraction]() {
					costs[eval] = this->makeEvaluation(
						sequences, 
						eval, 
						v_n_seeds[eval], 
						v_seed_ids[eval], 
						v_assignments[eval], 
						workloadFraction);
				});
			}

			for (int eval = 0; eval < numEvaluations; ++eval) {
				workers[eval].join();
			}

			// gather results
			for (int eval = 0; eval < numEvaluations; ++eval) {
				if (costs[eval] < best_cost) {
					delete[] assignments;
					delete[] seed_ids;

					best_cost = costs[eval];
					best_eval = eval;

					assignments = v_assignments[eval];
					seed_ids = v_seed_ids[eval];
					n_seeds = v_n_seeds[eval];
				}
				else {
					delete[] v_assignments[eval];
					delete[] v_seed_ids[eval];
				}
			}
		}
		else {
			for (int eval = 0; eval < numEvaluations; ++eval) {
				int local_n_seeds;
				int* local_seed_ids;
				int* local_assignments;

				float cost = makeEvaluation(sequences, eval, local_n_seeds, local_seed_ids, local_assignments, workloadFraction);
				if (cost < best_cost) {
					delete[] assignments;
					delete[] seed_ids;

					assignments = local_assignments;
					seed_ids = local_seed_ids;
					n_seeds = local_n_seeds;
					
					best_cost = cost;
					best_eval = eval;
				}	
			}
		}
	
		std::vector<CSequence*> seeds(n_seeds);
		for (int k = 0; k < n_seeds; ++k) {
			seeds[k] = sequences[seed_ids[k]];
		}

		// notify observers
		for (auto& o : observers) {
			o->notifySeedsSelected(seeds, depth);
		}

		// get histogram
		int* histogram = new int[seeds.size()];
		std::fill_n(histogram, seeds.size(), 0);
		for (int j = 0; j < n_seqs; ++j) {
			++histogram[assignments[j]];
		}

		// reserve memory for subgroups
		std::vector<std::vector<CSequence*>> subgroups(seeds.size());
		for (int k = 0; k < n_seeds; ++k) {
			subgroups[k].reserve(histogram[k]);
			assignments[seed_ids[k]] = k; // mark seeds as assigned to themselves
		}

		// add sequences to subgroups
		for (int j = 0; j < n_seqs; ++j) {
			subgroups[assignments[j]].push_back(sequences[j]);
		}

		// delete everything before proceeding with the recursion
		delete[] histogram;
		delete[] assignments;
		delete[] seed_ids;
		
		// process child nodes
		std::vector<int> subroots(seeds.size(), -1);

		if (parallel) {
			//
			// Parallel subtree processing
			//
			std::vector<std::thread> workers(n_threads);
			std::vector<tree_structure> local_trees;
			local_trees.reserve(seeds.size()); // to avoid reallocations

			struct SubtreeTask {
				std::vector<CSequence*>* subgroup;
				tree_structure* localTree;
				int previousTop;
			};
			RegisteringQueue<SubtreeTask> queue(1);

			// TODO: test this improvement
			/*
			// Process small (leaf) subgroups first so workers emit progress immediately.
			// Large subgroups (depth-1 CLARANS) run while leaves are already in progress.
			std::vector<int> order(n_seeds);
			std::iota(order.begin(), order.end(), 0);
			std::sort(order.begin(), order.end(), [&subgroups](int a, int b) {
				return subgroups[a].size() < subgroups[b].size();
			});
			*/
			
			// schedule tasks
			for (int k = 0; k < n_seeds; ++k) {
				auto& subgroup = subgroups[k];

				// create a subtree when more than 1 element
				if (subgroup.size() > 1) {
					local_trees.push_back(tree_structure());
					SubtreeTask task{ &subgroup, &local_trees.back(), previousTop };
					queue.Push(task);

					previousTop += (int) subgroup.size() - 1;
					subroots[k] = previousTop - 1;
				}
			}

			queue.MarkCompleted();

			// process tasks in threads
			for (auto& w : workers) {
				w = std::thread([this, &queue, depth, n_seqs, &workloadFraction] {
					SubtreeTask task;
					while (!queue.IsEmpty()) {
						if (queue.Pop(task)) {
							double workload = workloadFraction * task.subgroup->size() / n_seqs;
							this->doStep(*task.subgroup, *task.localTree, task.previousTop, false, depth + 1, workload);
						}
					}
				});
			}

			// wait for workers to finish
			for (auto& w : workers) {
				w.join();
			}

			// gather partial trees
			for (const auto& lt : local_trees) {
				tree.insert(tree.end(), lt.begin(), lt.end());
			}
		}
		else {
			//
			// Serial subtree processing
			//
			for (int k = 0; k < n_seeds; ++k) {
				auto& subgroup = subgroups[k];

				// create a subtree when more than 1 element
				if (subgroup.size() > 1) {
					tree_structure local_tree;
					double workload = workloadFraction * subgroup.size() / n_seqs;
					doStep(subgroup, local_tree, previousTop, false, depth + 1, workload);
					tree.insert(tree.end(), local_tree.begin(), local_tree.end());
					previousTop += (int) subgroup.size() - 1;
					subroots[k] = previousTop - 1;
				}
			}
		}

		//size_t previousTop = tree.size();
		tree_structure local_tree;
		partialGenerator->runPartial(seeds, local_tree);

		// correct node identifiers in the guide tree
		for (int node_id = 0; node_id < n_seeds - 1; ++node_id) {
			auto& node = local_tree[node_id];

			node.first = node.first < n_seeds
				? (subgroups[node.first].size() > 1 ? subroots[node.first] : seeds[node.first]->sequence_no)	// case: seed id - change to subroot or seq id 
				: node.first + previousTop - (int) n_seeds;	 // case: intermediate node

			node.second = node.second < n_seeds
				? (subgroups[node.second].size() > 1 ? subroots[node.second] : seeds[node.second]->sequence_no)	// case: seed id - change to subroot or seq id						 // case: seed id - change to subroot
				: node.second + previousTop - (int) n_seeds;	 // case: intermediate node
		}
		tree.insert(tree.end(), local_tree.begin(), local_tree.end());

	}
	else {

		//size_t previousTop = tree.size();

		partialGenerator->runPartial(sequences, tree);
		// correct node identifiers in the guide tree
		if (previousTop > n_seqs) {
			for (int node_id = 0; node_id < n_seqs - 1; ++node_id) {
				auto& node = tree[node_id];

				node.first = node.first < n_seqs
					? sequences[node.first]->sequence_no	// case: sequence id 
					: node.first + previousTop - n_seqs;	// case: intermediate node

				node.second = node.second < n_seqs
					? sequences[node.second]->sequence_no	 // case: sequence id 
					: node.second + previousTop - n_seqs;	// case: intermediate node
			}
		}

		if (progressReporter) {
			progress += workloadFraction;
			progressReporter->report(100.0 * progress);
		}
	}

	//LOG_VERBOSE << "Finished subtree of size: " << sequences.size() << endl;
}


// *******************************************************************
template <Distance _distance>
float FastTree<_distance>::makeEvaluation(
	std::vector<CSequence*>& sequences,
	int eval_num,
	int& n_seeds,
	int* & seed_ids,
	int* & assignments,
	double& workloadFraction)
{
	auto my_lcs = SIMDFunctions::instance().get_lcs_bp_class(NO_SYMBOLS, NO_VALID_AMINOACIDS);

	Transform<float, _distance> transform;
	
	size_t n_seqs = sequences.size();
	float* dists = new float[sequences.size() * 2]; // second row will be used later
	seed_ids = new int[numSeeds];

	float* dist_row = dists;

	uint32_t seed = (eval_num == 0)
		? std::mt19937::default_seed
		: refresh::hash::MurMur<uint32_t>()((uint32_t)eval_num);
	
	//LOG_NORMAL << "Evaluation " << eval_num << ", rng seed: " << seed << std::flush << endl;

	size_t n_local_comparisons = numPairwiseComparisons(sequences.size());
	size_t n_done = 0;

	if (clustering == nullptr) {
		n_seeds = randomSeeds(sequences, numSeeds, seed_ids, dist_row);
	}
	else {
		n_seeds = clusterSeeds(sequences, numSeeds, sampleSize, seed_ids, dist_row, seed);
		
		if (progressReporter) {
			size_t n_cmps = sampleSize * (sampleSize - 1) / 2;
			n_done += n_cmps;
			double delta = (double)n_cmps / n_local_comparisons;
			progress += delta * workloadFraction;
			progressReporter->report(100.0 * progress);
		}
	}

	//
	// Clustering 
	//
	// assume all sequences are clustered to 0'th seed at the beginning
	assignments = new int[n_seqs];
	std::fill_n(assignments, n_seqs, 0);

	// make assignments of all sequences to seeds
	float* current_row = dists + n_seqs;
	// there are already distances to 0'th seed 

	for (int k = 1; k < n_seeds; ++k) {
		calculateDistanceVector<CSequence*, float, decltype(transform)>(
			transform,
			sequences[seed_ids[k]],
			sequences.data(),
			n_seqs,
			current_row,
			my_lcs.get());

		for (int j = 0; j < n_seqs; ++j) {
			if (current_row[j] < dist_row[j]) { 	// use dist_row for storing smallest distances 
				dist_row[j] = current_row[j];
				assignments[j] = k;
			}
		}

		if (progressReporter) {
			double delta = (double)n_seqs / n_local_comparisons;
			n_done += n_seqs;
			progress += delta * workloadFraction;
			progressReporter->report(100.0 * progress);
		}
	}

	float cost = std::accumulate(dist_row, dist_row + n_seqs, 0.0f);
	
	delete[] dists;

	workloadFraction *= 1.0 - (double)n_done / n_local_comparisons;

	return cost;
}

// *******************************************************************
template <Distance _distance>
int FastTree<_distance>::randomSeeds(
	std::vector<CSequence*>& sequences,
	int n_seeds,
	int * seed_ids,
	float * dist_row)
{
	auto my_lcs = SIMDFunctions::instance().get_lcs_bp_class(NO_SYMBOLS, NO_VALID_AMINOACIDS);
	size_t n_seqs = sequences.size();

	Transform<float, _distance> transform;

	// calculate distances 0'th (longest) vs all (first row)
	calculateDistanceVector<CSequence*, float, decltype(transform)>(transform, sequences[0], sequences.data(), (int) n_seqs, dist_row, my_lcs.get());

	std::mt19937 mt;
	int* randomIds = new int[n_seqs];
	std::iota(randomIds, randomIds + n_seqs, 0);
	
	size_t furthestId = std::max_element(dist_row + 1, dist_row + n_seqs) - dist_row;
	std::swap(randomIds[1], randomIds[furthestId]);
	partial_shuffle(randomIds + 2, randomIds + n_seeds, randomIds + n_seqs, mt);

	std::copy(randomIds, randomIds + n_seeds, seed_ids);
	std::sort(seed_ids, seed_ids + n_seeds);
	delete[] randomIds;

	return n_seeds;
}

// *******************************************************************
template <Distance _distance>
int FastTree<_distance>::clusterSeeds(
	std::vector<CSequence*>& sequences,
	int n_seeds,
	int n_samples,
	int * seed_ids,
	float * dist_row,
	uint32_t seed
	)
{
	auto my_lcs = SIMDFunctions::instance().get_lcs_bp_class(NO_SYMBOLS, NO_VALID_AMINOACIDS);
	int n_seqs = (int)sequences.size();

	CSequence** samples = nullptr;
	int *sample_ids = nullptr;

	Transform<float, _distance> transform;

	// calculate distances 0'th (longest) vs all (first row)
	//CSequence ref(sequences[0]);
	calculateDistanceVector<CSequence*, float, decltype(transform)>(transform, sequences[0], sequences.data(), (int) n_seqs, dist_row, my_lcs.get());

	if (n_samples >= n_seqs) {
		// use all sequences as a sample - don't need to sample anything
		n_samples = n_seqs;
		samples = sequences.data();
	}
	else {

		std::mt19937 mt(seed);
		int* randomIds = new int[n_seqs];
		std::iota(randomIds, randomIds + n_seqs, 0);
		partial_shuffle(randomIds + 1, randomIds + n_samples, randomIds + n_seqs, mt);

		sample_ids = new int[n_samples];
		std::copy(randomIds, randomIds + n_samples, sample_ids);
		std::sort(sample_ids, sample_ids + n_samples);
	
		samples = new CSequence*[n_samples];
		for (int j = 0; j < n_samples; ++j) {
			samples[j] = sequences[sample_ids[j]];
		}
		delete[] randomIds;
	}

	//LOG_DEBUG << "Seqs count: " << sequences.size() << ", samples count: " << n_samples << std::endl;


	// calculate distance matrix
	float* distances = TriangleMatrix::allocate<float>(n_samples);
	this->calculateDistanceMatrix<CSequence*, float, decltype(transform)>(transform, samples, (int) n_samples, distances, my_lcs.get());
	
	// perform clustering
	(*clustering)(distances, n_samples, n_seeds, 1, seed_ids);

	// translate ids from sample space to sequence space
	if (sample_ids != nullptr) {
		for (int k = 0; k < n_seeds; ++k) {
			seed_ids[k] = sample_ids[seed_ids[k]];
		}

		//std::sort(seed_ids, seed_ids + n_seeds);

		delete[] samples;
	}

	// free memory
	delete[] distances;
	delete[] sample_ids;

	return n_seeds;
}

// *******************************************************************
// Explicit template specializations for specified distance measures

template class FastTree<Distance::indel_div_lcs>;
template class FastTree<Distance::indel075_div_lcs>;

