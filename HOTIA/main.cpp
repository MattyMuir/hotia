#include <print>

#include "Interval.h"
#include "BasicInterval.h"

#include "Timer.h"

int main()
{
	std::vector<hotia::SingleInterval> aVals{ { 1.0, 2.0 }, { 2.0, 3.0 } };
	hotia::BasicInterval a{ aVals };
	std::vector<hotia::SingleInterval> bVals{ { 4.0, 6.0 }, { 10.0, 20.0 }, { 2.5, 3.5 } };
	hotia::BasicInterval b{ bVals };

	hotia::BasicInterval res = a;
	TIMER(t);
	for (size_t i = 0; i < 10'000'000; i++)
	{
		res = res + a;
		res = res + b;
	}
	STOP_LOG(t);
	std::println("{}", res);
}