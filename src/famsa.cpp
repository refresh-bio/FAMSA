/*
This file is a part of FAMSA software distributed under GNU GPL 3 licence.
The homepage of the FAMSA project is https://github.com/refresh-bio/FAMSA

Authors: Sebastian Deorowicz, Agnieszka Debudaj-Grabysz, Adam Gudys
*/

#include <string>
#include <iostream>
#include <numeric>
#include <fstream>
#include <stdexcept>
#include <filesystem>

#include "./core/io_service.h"
#include "./core/params.h"
#include "./msa.h"
#include "./utils/timer.h"
#include "./utils/log.h"

#include "version.h"

#define VAL(str) #str
#define TOSTRING(str) VAL(str)

#undef min
#undef max

// ****************************************************************************
void profileAlignment(CParams& params) {
	
	vector<CGappedSequence*> result;
	memory_monotonic_safe mma(16 << 20, 64);
	
	LOG_VERBOSE << "Aligning " << params.input_file_name << " with " << params.input_file_name_2 << "\n";

	string inputs[2]{ params.input_file_name, params.input_file_name_2 };
	vector<CGappedSequence> profiles[2];
	size_t sizes[2];

	for (int i = 0; i < 2; ++i) {
		auto& profile = profiles[i];
		sizes[i] = IOService::loadFasta(inputs[i], profile, &mma);
		bool correct = (sizes[i] > 0) && std::all_of(profile.begin(), profile.end(), [&profile](const CGappedSequence& seq) {
			return seq.gapped_size == profile.front().gapped_size;
			});

		if (!correct) {
			throw std::runtime_error("Incorrect profile");
		}
	}

	CFAMSA profile_aligner(params);

	profile_aligner.adjustParams((int)(sizes[0] + sizes[1]));
	profile_aligner.alignProfiles(profiles[0], profiles[1]);

	profile_aligner.GetAlignment(result);

	IOService::saveAlignment(params.output_file_name, result, params.n_threads,
		params.gzippd_output ? params.gzip_level : -1, params.remove_rare_columns ? params.rare_column_threshold : 1.0f, profile_aligner.getActiveThreadPool(true));

}



// ****************************************************************************
int main(int argc, char *argv[])
{
	bool ok = true;

	try {

		Log::getInstance(Log::LEVEL_NORMAL).enable();
		Log::getInstance(Log::LEVEL_VERBOSE).disable();
		Log::getInstance(Log::LEVEL_DEBUG).disable();

		LOG_NORMAL << "FAMSA (Fast and Accurate Multiple Sequence Alignment) \n" 
			<< "  version " << FAMSA_VER 
		#ifdef GIT_COMMIT
			<< "-" << TOSTRING(GIT_COMMIT) 
		#endif
			<< " (" << FAMSA_DATE << ")\n"
			<< "  " << FAMSA_AUTHORS << "\n\n";

		bool showExpert = 0;
		CParams params;

		if (!params.parse(argc, argv, showExpert)) {
			// some parameters could be parsed - used default values for printing
			CParams def_params;
			def_params.show_usage(showExpert);
			return 0;
		}

		if (params.verbose_mode) {
			Log::getInstance(Log::LEVEL_VERBOSE).enable();
		}
		if (params.very_verbose_mode) {
			Log::getInstance(Log::LEVEL_VERBOSE).enable();
			Log::getInstance(Log::LEVEL_DEBUG).enable();
		}

		
		// profile - profile alignment
		if (params.profile_aligning) {
			profileAlignment(params);
			return 0;
		}
		
		CStopWatch timer, timer_loading, timer_saving;
		timer.StartTimer();

		
		memory_monotonic_safe mma(16 << 20, 64);
		vector<CGappedSequence*> result;
		vector<CSequence> sequences;

		LOG_NORMAL
			<< std::left << setw(20) << "Stage"
			<< std::right << setw(10) << "Status"
			<< setw(15) << "Time[s]"
			<< TAB << "Details"
			<< "\n\n";

		LOG_NORMAL
			<< std::left << setw(20) << "loading seqs"
			<< std::right << setw(10) << "0%";

		timer_loading.StartTimer();
		size_t input_seq_cnt = IOService::loadFasta(params.input_file_name, sequences, &mma);
		timer_loading.StopTimer();

		LOG_NORMAL << REV(10)
			<< setw(10) << "OK"
			<< setw(15) << setprecision(3) << timer_loading.GetElapsedTime()
			<< TAB << "#seqs: " << sequences.size() << " (input: " << params.input_file_name << ")" << endl;

		if (input_seq_cnt == 0) {
			// no sequences loaded - signal error
			throw(std::runtime_error("No (or incorrect) input file."));
		}
		else {
			// at least one input sequences - run alignment
			CFAMSA famsa(params);
			famsa.getStatistics().put("input.n_sequences", sequences.size());

			if (famsa.ComputeMSA(sequences)) {
				
				
				// Save alignment if it was generated
				if (famsa.GetAlignment(result)) {

					LOG_NORMAL
						<< std::left << setw(20) << "saving"
						<< std::right << setw(10) << "0%";

					timer_saving.StartTimer();

					famsa.getStatistics().put("alignment.length", result[0]->gapped_size);
					ok = IOService::saveAlignment(params.output_file_name, result, params.n_threads, 
						params.gzippd_output ? params.gzip_level : -1, params.remove_rare_columns ? params.rare_column_threshold : 1.0f, famsa.getActiveThreadPool(true));

					timer_saving.StopTimer();

					LOG_NORMAL << REV(10)
						<< setw(10) << "OK"
						<< setw(15) << setprecision(3) << timer_saving.GetElapsedTime()
						<< TAB << "#bytes: " << std::filesystem::file_size(params.output_file_name) << " (output: " << params.output_file_name << ")" << endl;

				}

				
				timer.StopTimer();

			

				LOG_NORMAL << endl
					<< std::left << setw(20) << "TOTAL"
					<< std::right << setw(10) << "OK"
					<< setw(15) << setprecision(3) << timer.GetElapsedTime() << endl;
			

				if (params.areStatsStored()) {
					famsa.getStatistics().put("time.save", timer_saving.GetElapsedTime());
					famsa.getStatistics().put("time.total", timer.GetElapsedTime());
					string stats = famsa.getStatistics().toString();

					if (params.verbose_mode || params.very_verbose_mode) {
						LOG_VERBOSE << endl << endl << "Statistics:" << endl << stats << endl;
					}

					if (params.stats_file_name.length()) {
						std::ofstream ofs(params.stats_file_name);
						ofs << "[stats]" << endl << stats;
						ofs.close();
					}
				}

			}
			else {
				throw(std::runtime_error("Some interal error occured"));
			}
		}

		sequences.clear();
	}
	catch (std::runtime_error& err) {
		LOG_NORMAL << endl << "[ERROR] " << err.what() << endl;
		ok = false;
	}

	return ok ? 0 : -1;
}
