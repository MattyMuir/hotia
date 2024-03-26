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
	std::uniform_real_distribution<double> dist{ -10.0, 10.0 };
	for (;;)
	{
		hotia::Interval x = hotia::Random(1, dist);

		hotia::Interval res1 = gamma(x);
		hotia::Interval res2 = gamma2(x);
		if (!hotia::EqualRepresentation(res1, res2))
			std::cout << std::format("{}\n==========\n", x);
	}
#endif

	/*
	
	d: false c: true
	[-8.657232334281618, -8.172662614756684] d:TF

	*/
	/*
	__m256d infs = _mm256_setr_pd(-8.657232334281618, 0, 0, 0);
	__m256d sups = _mm256_setr_pd(-8.172662614756684, 0, 0, 0);
	hotia::Interval x{ infs, sups, 1, { TF, F, F, F }, false, true };
	*/
	hotia::Interval x{ -0.005231428490850565, 1.692773970499728 };

	hotia::Interval res1 = gamma(x);
	hotia::Interval res2 = gamma2(x);

	std::cout << std::format("{}\n============\n", res1);
	std::cout << std::format("{}\n============\n", res2);
}