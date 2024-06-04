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
	static constexpr size_t Iter = 10'000;

	// Prepare data
	std::uniform_real_distribution<double> dist{ -10, 10 };
	std::vector<hotia::Interval> data;
	for (size_t i = 0; i < DataNum; i++)
		data.push_back(hotia::RandomClean(1, dist));

	// Test
	hotia::Interval c{ 0.0, 0.0 };

	TIMER(t);
	for (size_t iter = 0; iter < Iter; iter++)
	{
		for (size_t i = 0; i < DataNum - 1; i++)
			c = pow(data[i], data[i + 1]);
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
		hotia::Interval fast = hotia::Reduce(set.infs, set.sups, set.def.data(), set.allDef, set.allCont, set.intNum);

		if (!hotia::EqualRepresentation(naive, fast))
		{
			std::cout << "Error :( " << set.intNum << '\n';
		}
	}
}

int main()
{
	/* 
	d: true c: true
	[-5.393094696949459, -1.0508059312756735] d:T
	d: true c: true
	[-9.895415175108068, 0] d:T
	d: true c: true
	[-4.1653307344198, -1.0508059312756735] d:T
	d: true c: true
	[-9.895415175108068, -1] d:T
	*/

	hotia::Interval x{ -5.393094696949459, -1.0508059312756735 };
	hotia::Interval y{ -9.895415175108068, 0 };

	hotia::Interval subX{ -4.1653307344198, -1.0508059312756735 };
	hotia::Interval subY{ -9.895415175108068, -1 };

	hotia::Interval range = pow(x, y);
	hotia::Interval subrange = pow(subX, subY);

	std::cout << std::format("{}\n", range);
	std::cout << std::format("{}\n", subrange);
	std::cout << std::format("{}\n", hotia::IsSubset(range, subrange));
}