#pragma once
#include "progress_reporter.h"

#include <atomic>
#include <mutex>
#include <string>
#include <cmath>
#include <ios>
#include <iomanip>
#include <cstdio>

#include <chrono>

class UniversalProgress : public IProgressReporter
{
public:
	enum class Stage {
		Tree,
		Alignment,
		Refinement
	};
private:

	int precision;
	int fieldLen;
	Stage stage;

	double minStep; // minimum progress interval to report (in percentage)

	std::mutex mtx;
	std::atomic<double> lastValue = 0;
	std::chrono::high_resolution_clock::time_point lastTime;

public:

	UniversalProgress(int precision, int fieldLen, Stage stage)
		: precision(precision), fieldLen(fieldLen), stage(stage), minStep(std::pow(0.1, precision)) 
	{
		lastTime = std::chrono::high_resolution_clock::now();
	} 

	void report(double percent) override {

		std::chrono::duration<double> elapsed = std::chrono::high_resolution_clock::now() - lastTime;

		// 0% and 100% must always get through so the UI has a guaranteed start/end
		// signal - intermediate values are throttled by minStep/elapsed to avoid
		// flooding the console.
		bool boundary = (percent <= 0.0 || percent >= 100.0);

		if (boundary || (percent - lastValue >= minStep && elapsed.count() >= 0.1)) {
			std::lock_guard<std::mutex> lock(mtx);

#if defined(ARCH_WASM)
			fprintf(stderr, "\x01P%d %.1f\n", stage, percent);
			fflush(stderr);
#else
			LOG_NORMAL << REV(fieldLen) << std::fixed << std::setprecision(precision) << setw(fieldLen - 1) << percent << "%";
#endif
			lastValue = percent;
			lastTime = std::chrono::high_resolution_clock::now();
		}
	}
};