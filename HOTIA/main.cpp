#include <print>
#include <vector>

#include "hotia.h"

#define LEGACY_CPP
#include "Timer.h"

int main()
{
#if 1
	static constexpr size_t NUM = 1'000;
	static constexpr size_t REPEATS = 30'000;

	std::vector<hotia::Interval> data;
	for (size_t i = 0; i < NUM; i++)
		data.push_back(hotia::Random(4, std::uniform_real_distribution<double>{ 0.0, 1.0 }));

	TIMER(t);
	for (size_t repeat = 0; repeat < REPEATS; repeat++)
		for (size_t i = 0; i < NUM - 1; i++)
			hotia::Interval c = data[i] * data[i + 1];
	STOP_LOG(t);
#endif
}