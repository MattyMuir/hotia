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

void DoNotOptimize(const hotia::Interval&) __attribute__((noinline))
{

}

int main()
{
#if 1
	static constexpr size_t NumIter = 1'000;
	static constexpr size_t NumData = 1'000;

	// Prepare data
	static std::mt19937_64 gen{ std::random_device{}() };
	std::uniform_real_distribution<double> dist{ -10, 10 };
	std::vector<double> xs;
	std::vector<hotia::Interval> ys;
	for (size_t i = 0; i < NumData; i++)
	{
		xs.push_back(dist(gen));
		ys.push_back(hotia::RandomClean(4, dist));
	}

	TIMER(vectorized);
	for (size_t i = 0; i < NumIter; i++)
		for (size_t d = 0; d < NumData; d++)
			DoNotOptimize(hotia::mod(xs[d], ys[d]));
	STOP_LOG(vectorized);
#else

#endif
}