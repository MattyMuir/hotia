#include <limits>

#include <hotia.h>

template <typename Arithmetic>
Arithmetic Func(const Arithmetic& x, const Arithmetic& y)
{
	return sin(x * y) - sin(y - x * sin(x * y * exp(sin(y) - sin(x))));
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

	static constexpr double Inf = std::numeric_limits<double>::infinity();
	hotia::Interval x = {1, 2};
	std::cout << std::format("{}", sin(x));
}