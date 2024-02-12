#include <limits>

#include <hotia.h>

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

	hotia::Interval x = { 9, 12 };
	hotia::Interval res = 1 / (sin(x));
	std::cout << std::format("{}\n", res);
}