#include <vector>
#include <limits>

#include <hotia.h>

#include "../src/Reduction/reduction.h"
#include "../src/Testing/ReductionSet.h"
#include "../src/Testing/naivereduce.h"
#include "../src/Utility/nudge.h"
#include "../src/Random/ReciprocalDistribution.h"

void SpeedTest()
{
	static constexpr size_t DataNum = 1'000;
	static constexpr size_t Iter = 50'000;

	// Prepare data
	std::uniform_real_distribution<double> dist{ -200, 200 };
	std::vector<hotia::Interval> data;
	data.reserve(DataNum);
	for (size_t i = 0; i < DataNum; i++)
		data.push_back(hotia::RandomClean(1, dist));

	// Test
	hotia::Interval c{ 0.0, 0.0 };

	TIMER(t);
	for (size_t iter = 0; iter < Iter; iter++)
	{
		for (size_t i = 0; i < DataNum - 1; i++)
			c = data[i] / data[i + 1];
	}
	STOP_LOG(t);

	std::cout << std::format("{}\n", c);
}

void ReductionTest()
{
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
		hotia::Interval fast = hotia::Reduce(set.infs, set.sups, set.def, set.allDef, set.allCont, set.intNum);

		if (!hotia::EqualRepresentation(naive, fast))
		{
			std::cout << "Error :( " << set.intNum << '\n';
		}
	}
}

int main()
{
	//SpeedTest();
	
	hotia::Interval x{ -0.91999991159999950, -0.27999991159999948 };
	hotia::Interval y{ -0.74999993489999972, -0.10999993489999982 };
	hotia::Interval ret = cos(x) * sinh(y - tan(x) / tan(floor(x - y * exp(abs(pow(x, 2.0) + pow(y, 2.0)))))) - floor(tan(exp(y) / x));

	//hotia::Interval t{ -1.976262583365e-323, 1.976262583365e-323 };
	//hotia::Interval recip = hotia::Reciprocal(t);
}