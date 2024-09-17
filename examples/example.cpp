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
	static constexpr size_t Iter = 150'000;

	// Prepare data
	std::uniform_real_distribution<double> dist{ -1, 1 };
	std::vector<hotia::Interval> data;
	for (size_t i = 0; i < DataNum; i++)
		data.push_back(hotia::RandomClean(1, dist));

	// Test
	hotia::Interval c{ 0.0, 0.0 };

	TIMER(t);
	for (size_t iter = 0; iter < Iter; iter++)
	{
		for (size_t i = 0; i < DataNum; i++)
			c = hotia::log(data[i]);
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
	[-9.060648036444665e-173, 1] d:T
	[-3.52084826194443e-260, 1.7976931348623157e+308] d:T
	[3, 1.7976931348623157e+308] d:TF
	Parent Range:
	d: false c: false
	[-1, 1.7976931348623157e+308] d:TF
	 Sample:
	inf
	 SampleValue:
	[inf, inf]
	*/

	hotia::Interval x{ -INFINITY, INFINITY };
	hotia::Interval zero{ 0, 0.000000000001 };
	std::cout << std::format("{}\n", x * zero);
}