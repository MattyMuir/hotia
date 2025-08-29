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
	__m256d aInfs = _mm256_setr_pd(-6.0640962833193557, -3.5005223288910159, 5.7085162143479806, 2.952236968809e-312);
	__m256d aSups = _mm256_setr_pd(4.6789665494429240, 2.2400668440698968, 7.5426607649017470, 6.951277816438e-310);
	size_t aIntNum = 2;

	__m256d bInfs = _mm256_setr_pd(-0.059834402675940090, -3.3807368309844144, 2.952236968967e-312, 2.952236968927e-312);
	__m256d bSups = _mm256_setr_pd(0.67742131533951921, -3.0762420322382988, 1.029851997801e-311, 6.951277816438e-310);
	//__m256d bInfs = _mm256_setr_pd(-3.3807368309844144, 2.952236968967e-312, 2.952236968927e-312, 0);
	//__m256d bSups = _mm256_setr_pd(-3.0762420322382988, 1.029851997801e-311, 6.951277816438e-310, 0);
	size_t bIntNum = 2;

	hotia::Interval a{ aInfs, aSups, aIntNum };
	hotia::Interval b{ bInfs, bSups, bIntNum };

	hotia::Interval res = hotia::log(a, b);
	std::cout << std::format("{}\n", res);

	//std::uniform_real_distribution<double> dist{ -10, 10 };

	//for (;;)
		//hotia::log(hotia::Random(2, dist, true), hotia::Random(2, dist, true));
}