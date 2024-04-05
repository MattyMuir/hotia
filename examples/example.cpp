#include <vector>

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
	std::uniform_real_distribution<double> dist{ 0.1, 2 };
	std::vector<hotia::Interval> data;
	for (size_t i = 0; i < DataNum; i++)
		data.push_back(hotia::RandomClean(1, dist));

	// Test
	TIMER(t);
	for (size_t iter = 0; iter < Iter; iter++)
	{
		for (size_t i = 0; i < DataNum - 1; i++)
			hotia::Interval c = log2(data[i], data[i + 1]);
			//hotia::Interval c = log(data[i + 1] / log(data[i]));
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
	std::vector<hotia::Interval> bs{ { -3, -1 }, { -5, 0 }, { 0, 0 }, { -0.3, 0.4 }, { 0, 0.8 }, { 0.3, 0.6 }, { 0.6, 1.0 }, { 1.0, 1.0 }, { 0.7, 1.3 }, { 1.0, 3.5 }, { 2.5, 3.7 } };
	std::vector<hotia::Interval> xs = bs;

	for (const hotia::Interval& b : bs)
	{
		for (const hotia::Interval& x : xs)
		{
			std::cout << std::format("{:ns}\n", log2(b, x));
		}
	}
}