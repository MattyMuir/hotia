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
	std::uniform_real_distribution<double> dist{ 0, 10 };
	std::vector<hotia::Interval> data;
	for (size_t i = 0; i < DataNum; i++)
		data.push_back(hotia::Random(1, dist));

	// Test
	TIMER(t);
	for (size_t iter = 0; iter < Iter; iter++)
	{
		for (size_t i = 0; i < DataNum - 1; i++)
			hotia::Interval c = log(data[i], data[i + 1]);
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
	std::vector<hotia::Interval> xs{ { 0.2, 0.5 }, { 0.8, 1.0 }, { 0.8, 1.2 }, { 1.0, 1.2 }, { 1.5, 2 } };
	std::vector<hotia::Interval> bs{ { 0.2, 0.5 }, { 0.8, 1.0 }, { 0.8, 1.2 }, { 1.0, 1.2 }, { 1.5, 2 } };

	for (size_t bi = 0; bi < 5; bi++)
	{
		for (size_t xi = 0; xi < 5; xi++)
		{
			hotia::Interval b = bs[bi];
			hotia::Interval x = xs[xi];
			hotia::Interval res = log(b, x);

			std::cout << std::format("==== log({}, {}) ====\n", b, x);
			std::cout << std::format("{}\n\n", res);
		}
	}

	// ==== log([0.8, 1], [1, 1.2]) ====

	/*
	hotia::Interval b{ 0.8, 1.0 };
	hotia::Interval x{ 1, 1.2 };
	hotia::Interval res = log(b, x);
	std::cout << std::format("{}", res);
	*/
}