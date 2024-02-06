#include "hotia.h"

template <typename Arithmetic>
Arithmetic Func(const Arithmetic& x, const Arithmetic& y)
{
	Arithmetic term1 = (x * x * 2) / (y * 5 + x * 3) + x;
	Arithmetic term2 = y / term1;
	Arithmetic term3 = y * y * x / (1 - x);
	Arithmetic result = term2 - term3;
	return result;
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
		data.push_back(hotia::Random(2, dist));

	// Test
	TIMER(t);
	for (size_t iter = 0; iter < Iter; iter++)
	{
		for (size_t i = 0; i < DataNum - 1; i++)
			hotia::Interval c = data[i] * data[i + 1];
	}
	STOP_LOG(t);

	*/

	hotia::Interval x{ 0, 0.001 };
	hotia::Interval y{ 5, 5.1 };

	hotia::Interval range = Func(x, y);
	std::cout << std::format("{}", range);
}