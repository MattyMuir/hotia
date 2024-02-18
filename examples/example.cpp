#include <hotia.h>

template <typename Arithmetic>
Arithmetic Func(const Arithmetic& x, const Arithmetic& y)
{
	//return cos(x * y) - sin(y - x * tan(x * y * exp(cos(y) - sin(x))));
	hotia::Interval t1 = sin(x * x + y * y);
	hotia::Interval t2 = y * cos(x + y) + x * cos(y - x);
	hotia::Interval t2sq = t2 * t2;
	hotia::Interval negt1 = -t1;
	hotia::Interval t3 = (t1 - t2 * t2);
	hotia::Interval t4 = (-t1 - t2 * t2);
	return t3 * t4;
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
	
	hotia::Interval x{ -2.3875, -2.25 };
	hotia::Interval y{ -0.8375, -0.75 };
	hotia::Interval range = Func(x, y);
	std::cout << std::format("{}", range);
}