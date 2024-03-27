#include <hotia.h>

#include "../src/Reduction/reduction.h"
#include "../src/Testing/ReductionSet.h"
#include "../src/Testing/naivereduce.h"
#include "../src/Utility/nudge.h"

void SpeedTest()
{
	static constexpr size_t DataNum = 1'000;
	static constexpr size_t Iter = 5'000;

	// Prepare data
	std::uniform_real_distribution<double> dist{ -10, 10 };
	std::vector<hotia::Interval> data;
	for (size_t i = 0; i < DataNum; i++)
		data.push_back(hotia::Random(1, dist));

	// Test
	TIMER(t);
	for (size_t iter = 0; iter < Iter; iter++)
	{
		for (size_t i = 0; i < DataNum - 1; i++)
			hotia::Interval c = gamma2(data[i]);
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
	hotia::Interval x{ -143.9, -143.1 };
	hotia::Interval y{ 1, 2 };

	hotia::Interval t1 = exp((0.5 - x) * log(1 - x));
	hotia::Interval t2 = exp(x + 1.0 / (12 * (1 - x)) - 1.0);
	hotia::Interval t3 = gamma2(x);

	hotia::Interval res = y - t3 * t2 * t1;
	std::cout << std::format("{}", res);
	*/

	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d x = _mm256_setr_pd(-Infinity, 0, 0, 0);
	__m256d res = hotia::Next(x);
}