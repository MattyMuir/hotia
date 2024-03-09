#include <hotia.h>

#include "../src/Reduction/reduction.h"
#include "../src/Testing/ReductionSet.h"
#include "../src/Testing/naivereduce.h"

int main()
{
#if 0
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
#endif

	std::cout << "Checking...!\n";
	while (false)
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

	hotia::Interval x{ 0.5, 0.6 };
	hotia::Interval y{ 1.2, 1.3 };

	hotia::Interval t1 = cos(x * y);
	hotia::Interval t2 = exp(cos(y) - sin(x));
	hotia::Interval t3 = x * y * t2;
	hotia::Interval t4 = tan(t3);
	hotia::Interval t5 = y - x * t4;
	hotia::Interval t6 = sin(t5);
	hotia::Interval res1 = t1 - t6;

	hotia::Interval res2 = cos(x * y) - sin(y - x * tan(x * y * exp(cos(y) - sin(x))));
	std::cout << std::format("{}\n", res1);
	std::cout << std::format("{}", res2);
}