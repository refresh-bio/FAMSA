/*
This file is a part of FAMSA software distributed under GNU GPL 3 licence.
The homepage of the FAMSA project is https://github.com/refresh-bio/FAMSA

Authors: Sebastian Deorowicz, Agnieszka Debudaj-Grabysz, Adam Gudys
*/

#include "../core/profile.h"
#include "../core/sequence.h"
#include "../core/queues.h"
#include <assert.h>
#include <array>
#include <set>
#include <math.h>
#include <algorithm>
#include <stdio.h>
#include <thread>
#include <future>

#if not (defined(__EMSCRIPTEN__) || defined(__wasi__))
#include <refresh/thread_affinity/lib/thread_affinity.h>
#endif

#define max3(x, y, z)	(max((x), max((y), (z))))

#define NINF(x)		((x) < -999 ? -999: (x))

// ****************************************************************************
void CProfile::ParAlignSeqProf(CProfile* profile1, CProfile* profile2, uint32_t no_threads)
{
	size_t prof1_width = profile1->width;
	size_t prof2_width = profile2->width;

	size_t prof2_card = profile2->data.size();

	// The profile1 contains a single sequence so there are no gaps here
	symbol_t* seq1 = const_cast<symbol_t*>(profile1->data[0]->symbols);

	score_t gap_open = params->gap_open;
	score_t gap_ext = params->gap_ext;
	score_t gap_term_open = params->gap_term_open;
	score_t gap_term_ext = params->gap_term_ext;

	CDPMatrix matrix(prof1_width + 1, prof2_width + 1);

	const uint32_t buffering_depth = 8;
	std::vector<std::array<boundary_slot, buffering_depth>> boundary(no_threads - 1);

	for (auto& b : boundary)
	{
		b[0].row_consumed = 0;
		for (int i = 1; i < (int) buffering_depth; ++i)
			b[1].row_consumed = i - int(buffering_depth);
	}

	CProfileValues<score_t, NO_SYMBOLS>& scores2 = const_cast<CProfileValues<score_t, NO_SYMBOLS>&>(profile2->scores);

	// Precompute scores for gaps in profile2
	vector<dp_gap_costs> prof2_gaps;
	vector<dp_gap_corrections> gap_corrections;

	// Precompute gap corrections in profile2
	vector<score_t> n_gaps_prof2_to_change;
	vector<score_t> n_gaps_prof2_term_to_change;
	vector<score_t> gaps_prof2_change;

	vector<pair<score_t, score_t>> v_gap_corr;

	refresh::threads::active_thread_pool<>::pool_state_t pool_state;

	auto job_matrix_set_zeros = [&] {
		matrix.set_zeros(params->instruction_set);
		};

	auto job_gap_correction_resize = [&] {
		gap_corrections.resize(prof2_width + 1);
		};

	auto job_n_gaps_resize = [&] {
		n_gaps_prof2_to_change.resize(prof2_width + 1);
		n_gaps_prof2_term_to_change.resize(prof2_width + 1);
		gaps_prof2_change.resize(prof2_width + 1);
		v_gap_corr.resize(prof2_width + 1);
		};

	auto job_prof2_gaps = [&] {
		prof2_gaps.resize(prof2_width + 1);
		for (size_t j = 0; j <= prof2_width; ++j)
		{
			prof2_gaps[j].open = scores2.get_value(j, GAP_OPEN);
			prof2_gaps[j].ext = scores2.get_value(j, GAP_EXT);
			prof2_gaps[j].term_open = scores2.get_value(j, GAP_TERM_OPEN);
			prof2_gaps[j].term_ext = scores2.get_value(j, GAP_TERM_EXT);
		}
		};

	if (no_threads >= 4)
	{
		atp->launch([&] { job_matrix_set_zeros(); }, &pool_state);
		atp->launch([&] { job_gap_correction_resize(); }, &pool_state);
		atp->launch([&] { job_n_gaps_resize(); }, &pool_state);

		job_prof2_gaps();

		pool_state.busy_wait();
	}
	else if (no_threads == 3)
	{
		atp->launch([&] {job_matrix_set_zeros(); }, &pool_state);
		atp->launch([&] {job_gap_correction_resize(); job_n_gaps_resize(); }, &pool_state);
		job_prof2_gaps();

		pool_state.busy_wait();
	}
	else if (no_threads == 2)
	{
		atp->launch([&] {job_matrix_set_zeros(); }, &pool_state);
		job_prof2_gaps();
		job_n_gaps_resize();
		job_gap_correction_resize();

		pool_state.busy_wait();
	}
	else
	{
		job_matrix_set_zeros();
		job_prof2_gaps();
		job_n_gaps_resize();
		job_gap_correction_resize();
	}

	// Prepare ranges for threads
	vector<pair<int, int>> v_thr_range;

	if (prof2_width < no_threads)
		no_threads = (uint32_t)prof2_width;

	for (int i = 0; i < (int)no_threads; ++i)
		v_thr_range.emplace_back(1 + i * prof2_width / no_threads, 1 + (i + 1) * prof2_width / no_threads);

	// Boundary conditions
	if (prof2_width >= 1)
		matrix.set_dir_all(0, 1, direction_t::H);

	for (size_t j = 2; j <= prof2_width; ++j)
		matrix.set_dir_all(0, j, direction_t::H);

	score_t prof1_gap_term_open_curr_card = gap_term_open * prof2_card;
	score_t prof1_gap_term_ext_curr_card = gap_term_ext * prof2_card;

	for (size_t j = 1; j <= prof2_width; ++j)
	{
		DP_SolveGapsProblemWhenStarting(j, prof2_width, prof2_card, profile2,
			gap_corrections[j].n_gap_start_open, gap_corrections[j].n_gap_start_ext, gap_corrections[j].n_gap_start_term_open, gap_corrections[j].n_gap_start_term_ext);

		DP_SolveGapsProblemWhenContinuing(j, prof2_width, prof2_card, profile2,
			gap_corrections[j].n_gap_cont_ext, gap_corrections[j].n_gap_cont_term_ext);

#ifndef NO_GAP_CORRECTIONS
		n_gaps_prof2_to_change[j] = profile2->counters.get_value(j, GAP_OPEN);      //the number of gaps to be changed from gap_open into gap_ext 
		n_gaps_prof2_term_to_change[j] = profile2->counters.get_value(j, GAP_TERM_OPEN); //the number of gaps to be changed from term_open into term_ext
#else
		n_gaps_prof2_to_change[j] = 0;
		n_gaps_prof2_term_to_change[j] = 0;
#endif

		gaps_prof2_change[j] = n_gaps_prof2_to_change[j] * (gap_ext - gap_open) +
			n_gaps_prof2_term_to_change[j] * (gap_term_ext - gap_term_open);

		v_gap_corr[j].first = gap_open * gap_corrections[j].n_gap_start_open +
			gap_ext * gap_corrections[j].n_gap_start_ext +
			gap_term_open * gap_corrections[j].n_gap_start_term_open +
			gap_term_ext * gap_corrections[j].n_gap_start_term_ext;

		v_gap_corr[j].second =
			gap_ext * gap_corrections[j].n_gap_cont_ext +
			gap_term_ext * gap_corrections[j].n_gap_cont_term_ext;
	}

	dp_row_elem_t last_elem;

	for (size_t j = 0; j <= prof2_width; ++j)
		matrix.set_dir_all(0, j, direction_t::H);

	auto job_dp_align = [&](int t) {
		int my_id = t;
		int my_col_from = v_thr_range[my_id].first;
		int my_col_to = v_thr_range[my_id].second;

		dp_row_t curr_row(my_col_to - my_col_from + 1);
		dp_row_t prev_row(my_col_to - my_col_from + 1);

		if (my_id == 0)
		{
			prev_row[0].D = 0;
			prev_row[0].H = -infty;
			prev_row[0].V = -infty;

			prev_row[1].D = -infty;
			prev_row[1].H = prof2_gaps[1].term_open * 1;
			prev_row[1].V = -infty;
			matrix.set_dir_all(0, 1, direction_t::H);

			for (size_t j = 2; j < (size_t) my_col_to; ++j)
			{
				prev_row[j - my_col_from + 1].D = -infty;
				prev_row[j - my_col_from + 1].H = prev_row[j - my_col_from - 1 + 1].H + prof2_gaps[j].term_ext * 1;
				prev_row[j - my_col_from + 1].V = -infty;
			}
		}
		else
		{
			for (size_t j = my_col_from; j <= (size_t) my_col_to; ++j)
			{
				prev_row[j - my_col_from].D = -infty;
				prev_row[j - my_col_from].V = -infty;
			}

			prev_row[0].H = prof2_gaps[1].term_open * 1;
			for (size_t j = 2; j < (size_t) my_col_from; ++j)
				prev_row[0].H += prof2_gaps[j].term_ext * 1;

			for (size_t j = my_col_from; j < (size_t) my_col_to; ++j)
				prev_row[j - my_col_from + 1].H = prev_row[j - my_col_from].H + prof2_gaps[j].term_ext * 1;
		}

		if (my_id == (int) no_threads - 1)
			prev_row.back().H = -infty;

		// Calculate matrix interior
		for (size_t i = 1; i <= prof1_width; ++i)
		{
			// Boundary conditions
			if (my_id == 0)
			{
				curr_row[0].D = -infty;
				curr_row[0].H = -infty;
				matrix.set_dir_all(i, 0, direction_t::V);

				if (i < prof1_width)
				{
					if (i == 1)
						curr_row[0].V = max(prev_row[0].D, prev_row[0].V) + prof1_gap_term_open_curr_card;
					else
						curr_row[0].V = max(prev_row[0].D, prev_row[0].V) + prof1_gap_term_ext_curr_card;
				}
				else
					curr_row[0].V = -infty;
			}
			else
			{
				auto& slot = boundary[my_id - 1][i % buffering_depth];
				while (slot.row_ready.load(std::memory_order_acquire) < int(i))
					refresh::threads::utils::noop();

				curr_row[0].D = slot.D;
				curr_row[0].H = slot.H;
				curr_row[0].V = slot.V;

				slot.row_consumed.store(i, std::memory_order_release);
			}

			unsigned char* matrix_cell = matrix.get_cell(i, my_col_from - 1);

			auto ptr_prev_row = &prev_row[0];
			auto ptr_curr_row = &curr_row[0];

			for (int j = my_col_from; j < my_col_to; ++j)
			{
				// Get current cell of matrix for faster access
				++matrix_cell;
				//...........................................................................
				// Calcualte score for D
				//...........................................................................

				//analyzing an alignment of the column j of the profile 2 with the column i of the profile 1
				score_t* scores2_column = scores2.get_column(j);

				//an alignment of a column with another column, after an an alignment of two columns  
				score_t t = scores2_column[(uint8_t) seq1[i]];
				score_t t_D = ptr_prev_row->D;

				//..........................................................................
				//an alignment of a column with another column, after inserting a column of gaps before, into the profile 1
				score_t t_H = ptr_prev_row->H;

				//..........................................................................
				//an alignment of a column with another column, after inserting a column of gaps before, into the profile 2 
				score_t t_V = ptr_prev_row->V;

				//One has to check if there is a need of exchanging gap_opens/gap_term_opens (from the column of the profile 2 that is being just aligned) 
				//into gap_extensions/gap_term_extensions
				//If so, the value of the variable t has to be corrected

				t_V += gaps_prof2_change[j];

				if (t_D > t_H && t_D > t_V)
				{
					(ptr_curr_row + 1)->D = t_D + t;
					matrix.set_dir_D(matrix_cell, direction_t::D);
				}
				else if (t_H > t_V)
				{
					(ptr_curr_row + 1)->D = t_H + t;
					matrix.set_dir_D(matrix_cell, direction_t::H);
				}
				else
				{
					(ptr_curr_row + 1)->D = t_V + t;
					matrix.set_dir_D(matrix_cell, direction_t::V);
				}

				//...........................................................................
				// Calcualte score for H
				//...........................................................................
				//inserting a columns of gaps into the profile 1

				//the case when a column (i) was aligned with the column (j-1)

				score_t gap_corr = (i < prof1_width ? prof2_gaps[j].open : prof2_gaps[j].term_open);
				t_D = ptr_curr_row->D + gap_corr;

				//the case when a sequence of gaps is continued (another columnn of gaps is inserted)
				t_H = ptr_curr_row->H + (i < prof1_width ? prof2_gaps[j].ext : prof2_gaps[j].term_ext);

#ifdef ALWAYS_3_DIRS
				//the column of gaps is inserted into the profile 1 after a column of gaps in the profile 2
				if ((i > 1) && (j > 1))
				{
					t_V = ptr_curr_row->V + gap_corr;

					if (t_D > t_H && t_D > t_V)
					{
						(ptr_curr_row + 1)->H = t_D;
						matrix.set_dir_H(matrix_cell, direction_t::D);
					}
					else if (t_V > t_H)	//Attention!!! Swapping the checking order
					{
						(ptr_curr_row + 1)->H = t_V;
						matrix.set_dir_H(matrix_cell, direction_t::V);
					}
					else
					{
						(ptr_curr_row + 1)->H = t_H;
						matrix.set_dir_H(matrix_cell, direction_t::H);
					}
				}
				else
				{
					if (t_D > t_H)
					{
						(ptr_curr_row + 1)->H = t_D;
						matrix.set_dir_H(matrix_cell, direction_t::D);
					}
					else
					{
						(ptr_curr_row + 1)->H = t_H;
						matrix.set_dir_H(matrix_cell, direction_t::H);
					}
				}
#else // !ALWAYS_3_DIRS
				if (t_D > t_H)
				{
					(ptr_curr_row + 1)->H = t_D;
					matrix.set_dir_H(matrix_cell, direction_t::D);
				}
				else
				{
					(ptr_curr_row + 1)->H = t_H;
					matrix.set_dir_H(matrix_cell, direction_t::H);
				}
#endif // !ALWAYS_3_DIRS
				//...........................................................................
				// Calcualte score for V
				//...........................................................................
				//inserting a columns of gaps into the profile 2

				++ptr_prev_row;
				++ptr_curr_row;

				//the case when a column (i-1) was aligned with the column (j)
				gap_corr = v_gap_corr[j].first;
				t_D = ptr_prev_row->D + gap_corr;

				//the case when a sequence of gaps is continued (another columnn of gaps is inserted)
				t_V = ptr_prev_row->V + v_gap_corr[j].second;

#ifdef ALWAYS_3_DIRS
				if ((i > 1) && (j > 1))
				{
					t_H = ptr_prev_row->H + gap_corr;

					if (t_D > t_H && t_D > t_V)
					{
						ptr_curr_row->V = t_D;
						matrix.set_dir_V(matrix_cell, direction_t::D);
					}
					else if (t_H > t_V)
					{
						ptr_curr_row->V = t_H;
						matrix.set_dir_V(matrix_cell, direction_t::H);
					}
					else
					{
						ptr_curr_row->V = t_V;
						matrix.set_dir_V(matrix_cell, direction_t::V);
					}
				}
				else
				{
					if (t_D > t_V)
					{
						ptr_curr_row->V = t_D;
						matrix.set_dir_V(matrix_cell, direction_t::D);
					}
					else
					{
						ptr_curr_row->V = t_V;
						matrix.set_dir_V(matrix_cell, direction_t::V);
					}
				}
#else
				if (t_D > t_V)
				{
					ptr_curr_row->V = t_D;
					matrix.set_dir_V(matrix_cell, direction_t::D);
				}
				else
				{
					ptr_curr_row->V = t_V;
					matrix.set_dir_V(matrix_cell, direction_t::V);
				}
#endif //ALWAYS_3_DIRS
			}

			if (my_id < (int) no_threads - 1)
			{
				auto& slot = boundary[my_id][i % buffering_depth];
				while (slot.row_consumed.load(std::memory_order_acquire) < int(i) - int(buffering_depth))
					refresh::threads::utils::noop();           

				slot.D = curr_row.back().D;
				slot.H = curr_row.back().H;
				slot.V = curr_row.back().V;
				slot.row_ready.store(i, std::memory_order_release);
			}

			if (my_id == (int) no_threads - 1 && i == prof1_width)
				last_elem = curr_row.back();

			prev_row.swap(curr_row);
		}
		};

	for (auto t = 0; t < (int)no_threads - 1; ++t)
		atp->launch([&, t] {
		job_dp_align(t);
			}, &pool_state);

	job_dp_align(no_threads - 1);

	pool_state.busy_wait();

	// Construct alignment
	ConstructProfile(profile1, profile2, matrix, last_elem, no_threads);
}

// ****************************************************************************
void CProfile::ParAlignProfProf(CProfile* profile1, CProfile* profile2, uint32_t no_threads)
{
	size_t prof1_width = profile1->width;
	size_t prof2_width = profile2->width;

	size_t prof1_card = profile1->data.size();
	size_t prof2_card = profile2->data.size();

	score_t gap_open = params->gap_open;
	score_t gap_ext = params->gap_ext;
	score_t gap_term_open = params->gap_term_open;
	score_t gap_term_ext = params->gap_term_ext;

	CDPMatrix matrix(prof1_width + 1, prof2_width + 1);

	const uint32_t buffering_depth = 8;
	std::vector<std::array<boundary_slot, buffering_depth>> boundary(no_threads - 1);

	for(auto &b : boundary)
	{ 
		b[0].row_consumed = 0;
		for (int i = 1; i < (int) buffering_depth; ++i)
			b[1].row_consumed = i - (int) buffering_depth;
	}

	CProfileValues<score_t, NO_SYMBOLS>& scores1 = const_cast<CProfileValues<score_t, NO_SYMBOLS>&>(profile1->scores);
	CProfileValues<score_t, NO_SYMBOLS>& scores2 = const_cast<CProfileValues<score_t, NO_SYMBOLS>&>(profile2->scores);

	refresh::threads::active_thread_pool<>::pool_state_t pool_state;

	// Precompute scores for gaps for profile2
	vector<dp_gap_costs> prof2_gaps;
	vector<dp_gap_corrections> gap_corrections2;

	auto job_matrix_set_zeros = [&] {
		matrix.set_zeros(params->instruction_set);
		};

	if (no_threads >= 2)
	{
		atp->launch([&] {job_matrix_set_zeros(); }, &pool_state);

		prof2_gaps.resize(prof2_width + 1);
		gap_corrections2.resize(prof2_width + 1);

		pool_state.busy_wait();
	}
	else
	{
		job_matrix_set_zeros();
		prof2_gaps.resize(prof2_width + 1);
		gap_corrections2.resize(prof2_width + 1);
	}

	// Prepare ranges for threads
	vector<pair<int, int>> v_thr_range;

	if (prof2_width < no_threads)
		no_threads = (uint32_t)prof2_width;

	for (int i = 0; i < (int)no_threads; ++i)
		v_thr_range.emplace_back(1 + i * prof2_width / no_threads, 1 + (i + 1) * prof2_width / no_threads);

	//scoresX.get_value(j, GAP_OPEN) returns information of how the column j of the profile X aligns with a single gap_open
	//scoresX.get_value(j, GAP_EXT) returns information of how the column j of the profile X aligns with a single gap_ext
	//etc.
	//The task is to calculate how the column j of the profile X aligns with a column of gaps of different categories

	for (size_t j = 0; j <= prof2_width; ++j)
	{
		prof2_gaps[j].open = scores2.get_value(j, GAP_OPEN);
		prof2_gaps[j].ext = scores2.get_value(j, GAP_EXT);
		prof2_gaps[j].term_open = scores2.get_value(j, GAP_TERM_OPEN);
		prof2_gaps[j].term_ext = scores2.get_value(j, GAP_TERM_EXT);
	}

	// Boundary conditions
	if (prof2_width >= 1)
		matrix.set_dir_all(0, 1, direction_t::H);

	for (size_t j = 2; j <= prof2_width; ++j)
		matrix.set_dir_all(0, j, direction_t::H);

	// Precomputing for gap correction in the profile2
	vector<score_t> n_gaps_prof2_to_change(prof2_width + 1);
	vector<score_t> n_gaps_prof2_term_to_change(prof2_width + 1);
	vector<score_t> gaps_prof2_change(prof2_width + 1);

	for (size_t j = 1; j <= prof2_width; ++j)
	{
		DP_SolveGapsProblemWhenStarting(j, prof2_width, prof2_card, profile2,
			gap_corrections2[j].n_gap_start_open, gap_corrections2[j].n_gap_start_ext, gap_corrections2[j].n_gap_start_term_open, gap_corrections2[j].n_gap_start_term_ext);

		DP_SolveGapsProblemWhenContinuing(j, prof2_width, prof2_card, profile2,
			gap_corrections2[j].n_gap_cont_ext, gap_corrections2[j].n_gap_cont_term_ext);

#ifndef NO_GAP_CORRECTION
		n_gaps_prof2_to_change[j] = profile2->counters.get_value(j, GAP_OPEN);      //the number of gaps to be changed from gap_open into gap_ext 
		n_gaps_prof2_term_to_change[j] = profile2->counters.get_value(j, GAP_TERM_OPEN); //the number of gaps to be changed from term_open into term_ext

#else
		n_gaps_prof2_to_change[j] = 0;
		n_gaps_prof2_term_to_change[j] = 0;
#endif

		gaps_prof2_change[j] = n_gaps_prof2_to_change[j] * (gap_ext - gap_open) +
			n_gaps_prof2_term_to_change[j] * (gap_term_ext - gap_term_open);
	}

	vector<dp_gap_corrections> gap_corrections1(prof1_width + 1);
	// Precomputing for gap correction in the profile1
	for (size_t i = 1; i <= prof1_width; ++i)
	{
		DP_SolveGapsProblemWhenStarting(i, prof1_width, prof1_card, profile1,
			gap_corrections1[i].n_gap_start_open, gap_corrections1[i].n_gap_start_ext, gap_corrections1[i].n_gap_start_term_open, gap_corrections1[i].n_gap_start_term_ext);

		DP_SolveGapsProblemWhenContinuing(i, prof1_width, prof1_card, profile1,
			gap_corrections1[i].n_gap_cont_ext, gap_corrections1[i].n_gap_cont_term_ext);
	}

	dp_row_elem_t last_elem;

	for(size_t j = 0; j <= prof2_width; ++j)
		matrix.set_dir_all(0, j, direction_t::H);

	auto job_dp_align = [&](int t) {
		int my_id = t;
		int my_col_from = v_thr_range[my_id].first;
		int my_col_to = v_thr_range[my_id].second;

		// Frequency of symbols at all columns of profile1 and profile2
		array<pair<int, int>, 32> col1;

		dp_row_t curr_row(my_col_to - my_col_from + 1);
		dp_row_t prev_row(my_col_to - my_col_from + 1);

		if (my_id == 0)
		{
			prev_row[0].D = 0;
			prev_row[0].H = -infty;
			prev_row[0].V = -infty;

			prev_row[1].D = -infty;
			prev_row[1].H = prof2_gaps[1].term_open * prof1_card;
			prev_row[1].V = -infty;
			matrix.set_dir_all(0, 1, direction_t::H);

			for (size_t j = 2; j < (size_t) my_col_to; ++j)
			{
				prev_row[j - my_col_from + 1].D = -infty;
				prev_row[j - my_col_from + 1].H = prev_row[j - my_col_from - 1 + 1].H + prof2_gaps[j].term_ext * prof1_card;
				prev_row[j - my_col_from + 1].V = -infty;
			}
		}
		else
		{
			for (size_t j = my_col_from; j <= (size_t) my_col_to; ++j)
			{
				prev_row[j - my_col_from].D = -infty;
				prev_row[j - my_col_from].V = -infty;
			}

			prev_row[0].H = prof2_gaps[1].term_open * prof1_card;
			for (size_t j = 2; j < (size_t) my_col_from; ++j)
				prev_row[0].H += prof2_gaps[j].term_ext * prof1_card;

			for (size_t j = my_col_from; j < (size_t) my_col_to; ++j)
				prev_row[j - my_col_from + 1].H = prev_row[j - my_col_from].H + prof2_gaps[j].term_ext * prof1_card;
		}

		if (my_id == (int) no_threads - 1)
			prev_row.back().H = -infty;

		// Calculate matrix interior
		for (size_t i = 1; i <= prof1_width; ++i)
		{
			// Precompute scores for gaps for current and previous row of profile1
			//score_t prof1_gap_open_prev = scores1.get_value(i - 1, GAP_OPEN);
			score_t prof1_gap_open_curr = scores1.get_value(i, GAP_OPEN);
			//score_t prof1_gap_term_open_prev = scores1.get_value(i - 1, GAP_TERM_OPEN);
			score_t prof1_gap_term_open_curr = scores1.get_value(i, GAP_TERM_OPEN);
			score_t prof1_gap_ext_curr = scores1.get_value(i, GAP_EXT);
			score_t prof1_gap_term_ext_curr = scores1.get_value(i, GAP_TERM_EXT);

			// Boundary conditions
			if (my_id == 0)
			{
				curr_row[0].D = -infty;
				curr_row[0].H = -infty;
				matrix.set_dir_all(i, 0, direction_t::V);

				if (i < prof1_width)
				{
					if (i == 1)
						curr_row[0].V = max(prev_row[0].D, prev_row[0].V) + prof1_gap_term_open_curr * prof2_card;
					else
						curr_row[0].V = max(prev_row[0].D, prev_row[0].V) + prof1_gap_term_ext_curr * prof2_card;
				}
				else
					curr_row[0].V = -infty;
			}
			else
			{
				auto& slot = boundary[my_id - 1][i % buffering_depth];
				while (slot.row_ready.load(std::memory_order_acquire) < int(i))
					refresh::threads::utils::noop();

				curr_row[0].D = slot.D;
				curr_row[0].H = slot.H;
				curr_row[0].V = slot.V;

				slot.row_consumed.store(i, std::memory_order_release);
			}

			size_t col1_size = 0;
			size_t col1_n_non_gaps = 0;
			for (size_t k = 0; k < (size_t) NO_AMINOACIDS_AND_GAPS; ++k)
				if (profile1->counters.get_value(i, k))
				{
					size_t count = profile1->counters.get_value(i, k);
					col1[col1_size++] = make_pair(k, count);
					if (k < NO_AMINOACIDS)
						col1_n_non_gaps += count;
				}

#ifndef NO_GAP_CORRECTION
			size_t n_gaps_prof1_to_change = profile1->counters.get_value(i, GAP_OPEN);   //the number of gaps to be changed from gap_open into gap_ext
			size_t n_gaps_prof1_term_to_change = profile1->counters.get_value(i, GAP_TERM_OPEN); //the number of gaps to be changed from term_open into term_ext
#else
			size_t n_gaps_prof1_to_change = 0;
			size_t n_gaps_prof1_term_to_change = 0;
#endif

			unsigned char* matrix_cell = matrix.get_cell(i, my_col_from - 1);

			auto ptr_prev_row = &prev_row[0];
			auto ptr_curr_row = &curr_row[0];

			for (int j = my_col_from; j < my_col_to; ++j)
			{
				// Get current cell of matrix for faster access
				++matrix_cell;

				//...........................................................................
				// Calcualte score for D
				//...........................................................................

				//analyzing an alignment of the column j of the profile 2 with the column i of the profile 1
				score_t* scores2_column = scores2.get_column(j);

				//scores2_column contains information on how the column j aligns with a single character that could appear in the profile 1
				//the variable t is to store a cost of the alignment of the column j with a specific character (col1[k].first) 
				//of a concrete number of occurrences (col1[k].second) of the profile 1

				score_t t = 0;
				switch (col1_size)
				{
				case 3:
					t += col1[2].second * scores2_column[col1[2].first];
					FALL_THROUGH;
				case 2:
					t += col1[1].second * scores2_column[col1[1].first];
					FALL_THROUGH;
				case 1:
					t += col1[0].second * scores2_column[col1[0].first];
				case 0:
					break;
				default:
					for (size_t k = 0; k < col1_size; ++k)
						t += col1[k].second * scores2_column[col1[k].first];
				}

				//an alignment of a column with another column, after an an alignment of two columns  
				score_t t_D = ptr_prev_row->D + t;

				//..........................................................................
				//an alignment of a column with another column, after inserting a column of gaps before, into the profile 1
				score_t t_H = ptr_prev_row->H;

				//One has to check if there is a need of exchanging gap_opens/gap_term_opens (from the column of the profile 1 that is being just aligned) 
				//into gap_extensions/gap_term_extensions
				//If so, the value of the variable t has to be corrected, because it was computed with:
				//t += col1[k].liczba_gap_open * scores2_column[GAP_OPEN];
				//t += col1[k].liczba_gap_ext * scores2_column[GAP_EXT];
				//t += col1[k].liczba_gap_term_open * scores2_column[GAP_TERM_OPEN];
				//t += col1[k].liczba_gap_term_ext * scores2_column[GAP_TERM_EXT];

				if (n_gaps_prof1_to_change || n_gaps_prof1_term_to_change)
				{
					//correction by delta_t
					score_t delta_t = n_gaps_prof1_to_change * (scores2_column[(uint8_t) GAP_EXT] - scores2_column[(uint8_t)GAP_OPEN]) +
						n_gaps_prof1_term_to_change * (scores2_column[(uint8_t)GAP_TERM_EXT] - scores2_column[(uint8_t)GAP_TERM_OPEN]);

					t_H = t_H + t + delta_t;
				}
				else
					t_H = t_H + t;

				//..........................................................................
				//an alignment of a column with another column, after inserting a column of gaps before, into the profile 2
				score_t t_V = ptr_prev_row->V;

				t_V += t + gaps_prof2_change[j] * col1_n_non_gaps;

				if (t_D > t_H && t_D > t_V)
				{
					(ptr_curr_row + 1)->D = t_D;
					matrix.set_dir_D(matrix_cell, direction_t::D);
				}
				else if (t_H > t_V)
				{
					(ptr_curr_row + 1)->D = t_H;
					matrix.set_dir_D(matrix_cell, direction_t::H);
				}
				else
				{
					(ptr_curr_row + 1)->D = t_V;
					matrix.set_dir_D(matrix_cell, direction_t::V);
				}

				//...........................................................................
				// Calcualte score for H
				//...........................................................................
				//inserting a columns of gaps into the profile 1

				//the case when a column (i) was aligned with the column (j-1)
				score_t gap_corr = prof2_gaps[j].open * gap_corrections1[i].n_gap_start_open + prof2_gaps[j].ext * gap_corrections1[i].n_gap_start_ext +
					prof2_gaps[j].term_open * gap_corrections1[i].n_gap_start_term_open + prof2_gaps[j].term_ext * gap_corrections1[i].n_gap_start_term_ext;

				t_D = ptr_curr_row->D + gap_corr;

				//the case when a sequence of gaps is continued (another columnn of gaps is inserted)
				t_H = ptr_curr_row->H + prof2_gaps[j].ext * gap_corrections1[i].n_gap_cont_ext +
					prof2_gaps[j].term_ext * gap_corrections1[i].n_gap_cont_term_ext;

#ifdef ALWAYS_3_DIRS
				//the column of gaps is inserted into the profile 1 after a column of gaps in the profile 2
				if ((i > 1) && (j > 1))
				{
					t_V = ptr_curr_row->V + gap_corr;

					if (t_D > t_H && t_D > t_V)
					{
						(ptr_curr_row + 1)->H = t_D;
						matrix.set_dir_H(matrix_cell, direction_t::D);
					}
					else if (t_V > t_H)	//Attention!!! Swapping the checking order 
					{
						(ptr_curr_row + 1)->H = t_V;
						matrix.set_dir_H(matrix_cell, direction_t::V);
					}
					else
					{
						(ptr_curr_row + 1)->H = t_H;
						matrix.set_dir_H(matrix_cell, direction_t::H);
					}
				}
				else
				{
					if (t_D > t_H)
					{
						(ptr_curr_row + 1)->H = t_D;
						matrix.set_dir_H(matrix_cell, direction_t::D);
					}
					else
					{
						(ptr_curr_row + 1)->H = t_H;
						matrix.set_dir_H(matrix_cell, direction_t::H);
					}
				}
#else // !ALWAYS_3_DIRS
				if (t_D > t_H)
				{
					(ptr_curr_row + 1)->H = t_D;
					matrix.set_dir_H(matrix_cell, direction_t::D);
				}
				else
				{
					(ptr_curr_row + 1)->H = t_H;
					matrix.set_dir_H(matrix_cell, direction_t::H);
				}
#endif // !ALWAYS_3_DIRS
				//...........................................................................
				// Calcualte score for V
				//...........................................................................
				//inserting a columns of gaps into the profile 2

				++ptr_prev_row;
				++ptr_curr_row;

				//the case when a column (i-1) was aligned with the column (j)
				gap_corr = prof1_gap_open_curr * gap_corrections2[j].n_gap_start_open + prof1_gap_ext_curr * gap_corrections2[j].n_gap_start_ext +
					prof1_gap_term_open_curr * gap_corrections2[j].n_gap_start_term_open + prof1_gap_term_ext_curr * gap_corrections2[j].n_gap_start_term_ext;
				t_D = ptr_prev_row->D + gap_corr;

				//the case when a sequence of gaps is continued (another columnn of gaps is inserted)
				t_V = ptr_prev_row->V + prof1_gap_ext_curr * gap_corrections2[j].n_gap_cont_ext +
					prof1_gap_term_ext_curr * gap_corrections2[j].n_gap_cont_term_ext;

#ifdef ALWAYS_3_DIRS
				if ((i > 1) && (j > 1))
				{
					t_H = ptr_prev_row->H + gap_corr;

					if (t_D > t_H && t_D > t_V)
					{
						ptr_curr_row->V = t_D;
						matrix.set_dir_V(matrix_cell, direction_t::D);
					}
					else if (t_H > t_V)
					{
						ptr_curr_row->V = t_H;
						matrix.set_dir_V(matrix_cell, direction_t::H);
					}
					else
					{
						ptr_curr_row->V = t_V;
						matrix.set_dir_V(matrix_cell, direction_t::V);
					}
				}
				else
				{
					if (t_D > t_V)
					{
						ptr_curr_row->V = t_D;
						matrix.set_dir_V(matrix_cell, direction_t::D);
					}
					else
					{
						ptr_curr_row->V = t_V;
						matrix.set_dir_V(matrix_cell, direction_t::V);
					}
				}
#else
				if (t_D > t_V)
				{
					ptr_curr_row->V = t_D;
					matrix.set_dir_V(matrix_cell, direction_t::D);
				}
				else
				{
					ptr_curr_row->V = t_V;
					matrix.set_dir_V(matrix_cell, direction_t::V);
				}
#endif //ALWAYS_3_DIRS
			}

			if (my_id < (int) no_threads - 1)
			{
				auto& slot = boundary[my_id][i % buffering_depth];
				while (slot.row_consumed.load(std::memory_order_acquire) < int(i) - (int) buffering_depth)
					refresh::threads::utils::noop();             

				slot.D = curr_row.back().D;
				slot.H = curr_row.back().H;
				slot.V = curr_row.back().V;
				slot.row_ready.store(i, std::memory_order_release);
			}

			if (my_id == (int) no_threads - 1 && i == prof1_width)
				last_elem = curr_row.back();

			prev_row.swap(curr_row);
		}
	};

	for (auto t = 0; t < (int)no_threads - 1; ++t)
		atp->launch([&, t] { 
		job_dp_align(t); 
			}, &pool_state);

	job_dp_align(no_threads - 1);

	pool_state.busy_wait();

	// Construct alignment
	ConstructProfile(profile1, profile2, matrix, last_elem, no_threads);
}

// EOF
