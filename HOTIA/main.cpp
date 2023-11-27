#include <print>
#include <vector>

#include "hotia.h"
#include "Timer.h"

int main()
{
#if 1
	static constexpr size_t NUM = 1'000;
	static constexpr size_t REPEATS = 100'000;

	std::vector<hotia::Interval> data;
	for (size_t i = 0; i < NUM; i++)
		data.push_back(hotia::Random(rand() % 4 + 1));

	TIMER(t);
	for (size_t repeat = 0; repeat < REPEATS; repeat++)
		for (size_t i = 0; i < NUM - 1; i++)
			hotia::Interval c = data[i] + data[i + 1];
	STOP_LOG(t);
#endif
}