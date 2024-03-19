#include <hotia.h>

#include "../src/Reduction/reduction.h"
#include "../src/Testing/ReductionSet.h"
#include "../src/Testing/naivereduce.h"

void SpeedTest()
{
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
			hotia::Interval c = floor(data[i]);
	}
	STOP_LOG(t);
}

void ReductionTest()
{
	static constexpr double Infinity = std::numeric_limits<double>::infinity();

	std::cout << "Checking...!\n";
	for (;;)
	{
		hotia::ReductionSet set = hotia::RandomSet();

		/*
		hotia::ReductionSet set;
		set.infs[0] = _mm256_setr_pd(-Infinity, -0.65, 0, 0);
		set.sups[0] = _mm256_setr_pd(Infinity, 0.23, 0, 0);
		set.def = { F, F };
		set.allDef = false;
		set.allCont = true;
		set.intNum = 2;
		*/

		// === Naive Reduce ===
		auto setVec = hotia::SetToVector(set);
		hotia::Interval naive = hotia::NaiveReduce(setVec, set.allDef, set.allCont);

		// === Fast Reduce ===
		hotia::Interval fast = hotia::Reduce(set.infs, set.sups, set.def.data(), set.allDef, set.allCont, set.intNum);

		if (!hotia::EqualRepresentation(naive, fast))
		{
			std::cout << "Error :( " << set.intNum << '\n';
		}
	}
}

int main()
{
#if 0
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	hotia::Interval x{ { { 1.2, 3.5 }, { 4.4, 4.7} } };

	hotia::Interval res = floor(x);
	std::cout << std::format("{}", res);
#endif

	SpeedTest();

	/*
	hotia::Interval x{ -3.1, -3.0 };
	hotia::Interval y{ 0.5, 0.6 };

	hotia::Interval flrTerm = tan(x * sin(y) - y * sin(x));
	std::cout << std::format("{}\n", flrTerm);

	hotia::Interval res = tan(x * y - 1.0 / cos(x)) - floor3(flrTerm);
	std::cout << std::format("-------\n{}\n", res);
	*/

	//SpeedTest();
}