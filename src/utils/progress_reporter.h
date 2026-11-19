#pragma once

class IProgressReporter
{
public:
	virtual void report(double progress) = 0;
};