#include <iostream>
#include <format>
#include <vector>
#include <random>
#include <limits>

#include "hotia.h"
#include "../src/Reduction/reduction.h"

template <typename Arithmetic>
Arithmetic Pow(const Arithmetic& x, size_t num)
{
	Arithmetic res = x;
	for (size_t i = 0; i < num - 1; i++)
		res = res * x;
	return res;
}

template <typename Arithmetic>
Arithmetic Func(const Arithmetic& x, const Arithmetic& y)
{
	hotia::Interval firstTerm = Pow(x, 3) - x;
	hotia::Interval denom = y - x + Pow(y, 3);
	hotia::Interval secondTerm = x / denom;
	return firstTerm - secondTerm;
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

	hotia::Interval x = { 2, 5 };
	hotia::Interval y = { -3, 4 };
	hotia::Interval w = { 10, 11 };
	hotia::Interval z = { -3, 1000 };

	hotia::Interval result1 = x / y;
	hotia::Interval result2 = w / z;
	hotia::Interval result3 = result1 * result2;
	std::cout << std::format("{}", result3);
}