/*
This file is a part of FAMSA software distributed under GNU GPL 3 licence.
The homepage of the FAMSA project is https://github.com/refresh-bio/FAMSA

Authors: Sebastian Deorowicz, Agnieszka Debudaj-Grabysz, Adam Gudys
*/

#pragma once

#include "AbstractTreeGenerator.h"
#include "IPartialGenerator.h"
#include "Clustering.h"

#include <atomic>
#include <functional>
#include <memory>
#include <vector>

class IFastTreeObserver{
public:
	void virtual notifySeedsSelected(const std::vector<CSequence*>& seeds, int depth) = 0;
};

template <Distance _distance>
class FastTree : public AbstractTreeGenerator {
public:

	FastTree(
		int n_threads, 
		instruction_set_t instruction_set,
		std::shared_ptr<IPartialGenerator> partialGenerator, 
		int numSeeds,
		int sampleSize,
		int numEvaluations,
		int threshold,
		std::shared_ptr<IClustering> clustering);

	virtual void run(std::vector<CSequence*>& sequences, tree_structure& tree) override;

	void registerObserver(std::shared_ptr<IFastTreeObserver> o) {
		observers.push_back(o);
	}

protected:
	std::shared_ptr<IPartialGenerator> partialGenerator;
	int numSeeds;
	int sampleSize;
	int numEvaluations;
	int threshold;
	std::shared_ptr<IClustering> clustering;

	std::vector<std::shared_ptr<IFastTreeObserver>> observers;

	std::atomic<double> progress{ 0.0 };
	
	void doStep(
		std::vector<CSequence*>& sequences, 
		tree_structure& tree, 
		int previousTop, 
		bool parallel, 
		int depth,
		double workloadFraction);

	int randomSeeds(
		std::vector<CSequence*>& sequences,
		int n_seeds,
		int * seed_ids,
		float * similarity_row);

	int clusterSeeds(
		std::vector<CSequence*>& sequences,
		int n_seeds,
		int n_samples,
		int * seed_ids,
		float * similarity_row,
		uint32_t seed);

	float makeEvaluation(
		std::vector<CSequence*>& sequences,
		int eval_num,
		int & n_seeds,
		int*& seed_ids,
		int*& assignments,
		double& workloadFraction);


	size_t numPairwiseComparisons(size_t n_seqs) const {
		
		size_t out = 0;

		// if recursion goes on
		if (n_seqs <= threshold) {
			out = n_seqs * (n_seqs - 1) / 2; // bottom comparison
		}
		else {
			out = sampleSize * (sampleSize - 1) / 2; // sample comparison
			out += numSeeds * n_seqs;

			// assume equal distribution of sequences among seeds
			size_t subgroup_size = n_seqs / numSeeds;
			for (int i = 0; i < numSeeds; ++i) {
				out += numPairwiseComparisons(subgroup_size);
			}

			// the rest
			out += numPairwiseComparisons(n_seqs - subgroup_size * numSeeds);
		}
		
		return out;
	}
};
