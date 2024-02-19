#include <hotia.h>

int main()
{
#if 0
	static constexpr size_t DataNum = 1'000;
	static constexpr size_t Iter = 200'000;

	// Prepare data
	std::uniform_real_distribution<double> dist{ -1, 1 };
	std::vector<hotia::Interval> data;
	for (size_t i = 0; i < DataNum; i++)
		data.push_back(hotia::Random(rand() % 4 + 1, dist));

	// Test
	TIMER(t);
	for (size_t iter = 0; iter < Iter; iter++)
	{
		for (size_t i = 0; i < DataNum - 1; i++)
			hotia::Interval c = sign(data[i]);
	}
	STOP_LOG(t);
#endif

#if 1
	for (;;)
	{
		std::uniform_real_distribution<double> dist{ -1, 1 };
		hotia::Interval x = hotia::Random(rand() % 4 + 1, dist);

		hotia::Interval sign1 = slow_sign(x);
		hotia::Interval sign2 = sign(x);

		if (!hotia::EqualRepresentation(sign1, sign2))
		{
			std::cout << "Error!\n";
		}
	}
#endif
}