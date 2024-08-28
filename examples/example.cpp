#include <vector>
#include <limits>

#include <hotia.h>

#include "../src/Reduction/reduction.h"
#include "../src/Testing/ReductionSet.h"
#include "../src/Testing/naivereduce.h"
#include "../src/Utility/nudge.h"

void SpeedTest()
{
	static constexpr size_t DataNum = 1'000;
	static constexpr size_t Iter = 8'000;

	// Prepare data
	std::uniform_real_distribution<double> dist{ -0.3678794411, 10 };
	std::vector<hotia::Interval> data;
	for (size_t i = 0; i < DataNum; i++)
		data.push_back(hotia::RandomClean(4, dist));

	// Test
	hotia::Interval c{ 0.0, 0.0 };

	TIMER(t);
	for (size_t iter = 0; iter < Iter; iter++)
	{
		for (size_t i = 0; i < DataNum - 1; i++)
			c = hotia::lambertw(0, data[i]);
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
	/*
	Parent:
	d: false c: false
	[-1.786212417281713e+167, -3] d:F
	[-6.316419977790466e+112, -1.5786113468982071e+88] d:F
	[-174.09512910482542, 5.608931506479918e+226] d:TF
	Parent Range:
	d: false c: false
	[-inf, -1.01624309e-315] d:TF
	[2.30904289e-315, inf] d:TF
	 Sample:
	-174.09512910482542
	 SampleValue:
	[-1.016243083e-315, -1.01624308e-315]
	*/

	hotia::Interval x{ -174.09512910482542, 5.608931506479918e+226 };
	hotia::Interval y = gamma(x);

	std::cout << std::format("{}\n", y);
}