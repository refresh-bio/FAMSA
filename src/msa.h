/*
This file is a part of FAMSA software distributed under GNU GPL 3 licence.
The homepage of the FAMSA project is https://github.com/refresh-bio/FAMSA

Authors: Sebastian Deorowicz, Agnieszka Debudaj-Grabysz, Adam Gudys
*/

#ifndef _MSA_H
#define _MSA_H

#include <string>
#include <vector>
#include <set>
#include <unordered_set>
#include <random>
#include <thread>
#include <mutex>
#include <memory>
#include <condition_variable>

#include "./core/queues.h"
#include "./core/sequence.h"
#include "./core/profile.h"
#include "./core/params.h"
#include "./utils/timer.h"
#include "./utils/statistics.h"
#include "./utils/progress_reporter.h"

#if not (defined(__EMSCRIPTEN__) || defined(__wasi__))
#include <refresh/thread_affinity/lib/thread_affinity.h>
#endif

#include <refresh/active_thread_pool/lib/active_thread_pool.h>

class AbstractTreeGenerator;

class CFAMSA 
{
protected:
	static const int TIMER_SORTING = 0;
	static const int TIMER_TREE_BUILD = 1;
	static const int TIMER_ALIGNMENT = 2;
	static const int TIMER_REFINMENT = 3;
	static const int TIMER_TREE_STORE = 4;
	static const int TIMER_DUPLICATE_REMOVAL = 5;

	CParams params;
	instruction_set_t instruction_set;
	
#if not (defined(__EMSCRIPTEN__) || defined(__wasi__))
	refresh::thread_affinity_group atp_thread_affinity_group;
#endif

	refresh::threads::active_thread_pool<> *atp{nullptr};

	vector<vector<score_t>> score_matrix;
	vector<score_t> score_vector;

	vector<CGappedSequence> gapped_sequences;

	unordered_map<size_t, CProfile*> profiles;
	CProfile *final_profile;

	mt19937 rnd_rfn;

	unordered_set<int> already_refined;

	CStopWatch timers[6];

	Statistics statistics;

#ifdef DEBUG_MODE
	double estimated_identity;
#endif
	
	void initScoreMatrix();
 
#ifdef DEVELOPER_MODE
	vector<CSequence> ref_sequences;
	bool LoadRefSequences();
#endif

	void RefineRandom(CProfile* profile_to_refine, vector<size_t> &dest_prof_id);
	void RefineMostEmptyAndFullColumn(CProfile *profile_to_refine, vector<size_t> &dest_prof_id, vector<size_t> &gap_stats, bool valid_gap_stats);

	std::shared_ptr<AbstractTreeGenerator> createTreeGenerator(const CParams& params);
	
	void sortAndExtendSequences(std::vector<CSequence>& sequences);
	void extendSequences(std::vector<CSequence>& sequences);
	void shrinkSequences(std::vector<CSequence>& sequences);
	void removeDuplicates(std::vector<CSequence*>& sorted_seqs, std::vector<int>& original2sorted);

public:	
	CFAMSA(CParams& _params);
	~CFAMSA();

	CProfile* ComputeAlignment(std::vector<CGappedSequence*>& gapped_sequences, tree_structure& guide_tree, IProgressReporter* progressReporter);
#ifdef DEBUG_MODE
	bool RefineAlignment(string output_file_name = "", uint32_t no_threads);
#else
	bool RefineAlignment(CProfile *&profile_to_refine, uint32_t no_threads, IProgressReporter* progressReporter);
#endif

	bool GetAlignment(vector<CGappedSequence*> &result);
    void adjustParams(int n_seqs);
	
	score_t GetScore() { return final_profile != nullptr ? final_profile->total_score : 0;  }
	
	const Statistics& getStatistics() const { return statistics;  }
	Statistics& getStatistics() { return statistics; }

	refresh::threads::active_thread_pool<>* getActiveThreadPool(bool createIfNull) { 
		if (createIfNull && atp == nullptr) {
#if not (defined(__EMSCRIPTEN__) || defined(__wasi__))
			atp = new refresh::threads::active_thread_pool<>(0, params.n_threads, std::chrono::milliseconds(2), [this](std::function<void()> f) { return this->atp_thread_affinity_group.new_thread(std::move(f)); });
#else
			atp = new refresh::threads::active_thread_pool<>(params.n_threads, params.n_threads);
#endif
		}

		return atp; 
	}

	

#ifdef DEBUG_MODE
	double GetEstimatedIdentity()
	{
		return estimated_identity;
	};
#endif

	bool ComputeMSA(vector<CSequence>& sequences);

	bool alignProfiles(vector<CGappedSequence>& p1, vector<CGappedSequence>& p2);
};

#endif
