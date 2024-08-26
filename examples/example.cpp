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
	// Constants
	static constexpr double Infinity = std::numeric_limits<double>::infinity();

#if 0
	/*
	d: false c: false
	[6.4457267923667e+154, 2.9412226047393045e+175] d:TF
	[-inf, 2.8857360386447244e+269] d:F
	*/

	size_t intNum = 2;
	__m256d infs = _mm256_setr_pd(6.4457267923667e+154, -Infinity, 0, 0);
	__m256d sups = _mm256_setr_pd(2.9412226047393045e+175, 2.8857360386447244e+269, 0, 0);
	std::array<Trinary, 4> def{ TF, F, TF, TF };
	bool allDef = false;
	bool allCont = false;

	hotia::Interval parent{ infs, sups, intNum, def, allDef, allCont };
	hotia::Interval range = acosh(parent);

	std::cout << std::format("{}", range);
#else

	double x = std::numeric_limits<double>::max();
	double res = hotia::LambertW0(x);
	std::cout << res << '\n';

#endif
}