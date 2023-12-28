#include <iostream>
#include <format>
#include <vector>
#include <random>

#include "hotia.h"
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
#else

	__m256d infs[2];
	__m256d sups[2];

	infs[0] = _mm256_setr_pd(0, 2, 4, 6);
	infs[1] = _mm256_setr_pd(6, 5, 6, 6);

	sups[0] = _mm256_setr_pd(1, 3, 5, 7);
	sups[1] = _mm256_setr_pd(7, 7, 7, 7);

	Trinary def[16];
	for (size_t i = 0; i < 16; i++) def[i] = T;
	Trinary cont[16];
	for (size_t i = 0; i < 16; i++) cont[i] = T;

	auto reduced = hotia::Reduce(infs, sups, def, cont, 8);
	std::cout << std::format("{}\n", reduced);

#endif
}