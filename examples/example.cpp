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
			hotia::Interval c = data[i] / data[i + 1];
	}
	STOP_LOG(t);
}

void ReductionTest()
{
	std::cout << "Checking...!\n";
	for (;;)
	{
		hotia::ReductionSet set = hotia::RandomSet();

		/*
		hotia::ReductionSet set;
		set.infs[0] = _mm256_setr_pd(-0.05, -0.318, 0.699, 0.352);
		set.infs[1] = _mm256_setr_pd(-0.613, 0.098, 0, 0);
		set.sups[0] = _mm256_setr_pd(-0.04, -0.033, 0.98, 0.677);
		set.sups[1] = _mm256_setr_pd(-0.534, 0.110, 0, 0);
		set.intNum = 6;
		set.def = { T, TF, T, T, T, T };
		set.cont = { TF, T, TF, TF, T, T };
		*/

		// === Naive Reduce ===
		auto setVec = hotia::SetToVector(set);
		hotia::Interval naive = hotia::NaiveReduce(setVec, set.allDef, set.allCont);

		// === Fast Reduce ===
		hotia::Interval fast = hotia::Reduce(set.infs, set.sups, set.def.data(), set.allDef, set.allCont, set.intNum);

		if (!hotia::EqualRepresentation(naive, fast) && (setVec.size() == 6))
		{
			std::cout << "Error :( " << set.intNum << '\n';
		}
	}
}

int main()
{
	hotia::Interval x{ -7.500, -7.1875 };
	hotia::Interval y{ -9.375, -9.0625 };

	hotia::Interval arg = exp(cos(x) - y / (x * sin(y * cos(x))));
	std::cout << std::format("{}\n", arg);
	hotia::Interval res = tan(arg);
	std::cout << std::format("{}\n", res);
}