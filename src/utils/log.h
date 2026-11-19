/*
This file is a part of FAMSA software distributed under GNU GPL 3 licence.
The homepage of the FAMSA project is https://github.com/refresh-bio/FAMSA

Authors: Sebastian Deorowicz, Agnieszka Debudaj-Grabysz, Adam Gudys

*/
#pragma once

#include <iostream>
#include <vector>
#include <memory>
#include <string>
#include <cstdint>
#include <cstring>

#define LOG_NORMAL Log::getInstance(Log::LEVEL_NORMAL)
#define LOG_VERBOSE Log::getInstance(Log::LEVEL_VERBOSE)
#define LOG_DEBUG Log::getInstance(Log::LEVEL_DEBUG)

//#define REV(n_chars) "\033[" << n_chars << "D"
#define REV(n_chars) "\033[10D"
#define TAB "\t\t"

// *****************************************************************************************
//
class Log
{
public:
	static const int LEVEL_NORMAL;
	static const int LEVEL_VERBOSE;
	static const int LEVEL_DEBUG;

	void enable()	{ enabled = true; }
	void disable()	{ enabled = false; }
	bool isEnabled() const { return enabled; }
	
	// *****************************************************************************************
	//
	static Log& getInstance(int level) {
		static std::vector<std::shared_ptr<Log>> logs;
		if (logs.size() == 0) {
			logs.push_back(std::shared_ptr<Log>(new Log()));
			logs.push_back(std::shared_ptr<Log>(new Log()));
			logs.push_back(std::shared_ptr<Log>(new Log()));
		}

		return *logs[level];
	}

	// *****************************************************************************************
	//
	template <class T>
	Log& operator<<(T v) {
		if (enabled) { *out << v; }
		return *this;
	}

	Log& operator<< (std::ostream& (*pf)(std::ostream&));
	Log& operator<< (std::ios& (*pf)(std::ios&));
	Log& operator<< (std::ios_base& (*pf)(std::ios_base&));

	static std::string formatLargeNumber(uint64_t num, int minWidth = 0);

protected:
	bool enabled;
	std::ostream* out;

	Log();
};
