#include <iostream>
#include <format>
#include <vector>
#include <random>
#include <limits>

#include "hotia.h"
#include "../src/Reduction/reduction.h"

template <typename Arithmetic>
Arithmetic Func(const Arithmetic& x, const Arithmetic& y)
{
	return y / x - x;
}

int main()
{
	/*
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
	*/

	hotia::Interval x = { -10, 0 };
	hotia::Interval y = { -10, 0 };

	hotia::Interval res = Func(x, y);
	std::cout << std::format("{}", res);
}