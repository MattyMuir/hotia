#include <hotia.h>

#include "../src/Reduction/reduction.h"

int main()
{
#if 0
	static constexpr size_t DataNum = 1'000;
	static constexpr size_t Iter = 20'000;

	// Prepare data
	std::uniform_real_distribution<double> dist{ -1, 1 };
	std::vector<hotia::Interval> data;
	for (size_t i = 0; i < DataNum; i++)
		data.push_back(hotia::Random(4, dist));

	// Test
	TIMER(t);
	for (size_t iter = 0; iter < Iter; iter++)
	{
		for (size_t i = 0; i < DataNum - 1; i++)
			hotia::Interval c = data[i] / data[i + 1];
	}
	STOP_LOG(t);
#endif

	__m256d infs = _mm256_setr_pd(1, 3, 5, 7);
	__m256d sups = _mm256_setr_pd(2, 6, 6, 8);
	Trinary def[4] = { F, T, T, T };
	Trinary cont[4] = { T, T, T, T };

	hotia::Interval res = hotia::Reduce(&infs, &sups, def, cont, 4);
	std::cout << std::format("{}\n", res);
}