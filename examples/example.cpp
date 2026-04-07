#include <vector>
#include <limits>

#include <hotia.h>

#include "../src/Reduction/reduction.h"
#include "../src/Testing/ReductionSet.h"
#include "../src/Testing/naivereduce.h"
#include "../src/Utility/nudge.h"

template <typename T>
__attribute__((always_inline)) inline void DoNotOptimize(T const& value)
{
	asm volatile("" : : "r,m"(value) : "memory");
}

void SpeedTest()
{
	static constexpr size_t NumData = 6'000;
	static constexpr size_t NumIter = 6'000;

	std::vector<hotia::Interval> xs, ys;
	std::uniform_real_distribution<double> dist{ -10.0, 10.0 };
	for (size_t d = 0; d < NumData; d++)
	{
		xs.push_back(hotia::Random(4, dist, false));
		//ys.push_back(hotia::Random(4, dist, false));
	}

	TIMER(old);
	for (size_t i = 0; i < NumIter; i++)
	{
		for (size_t d = 0; d < NumData; d++)
		{
			const hotia::Interval& x = xs[d];
			//const hotia::Interval& y = ys[d];
			hotia::Interval res = hotia::Reciprocal(x);
			DoNotOptimize(res);
		}
	}
	STOP_LOG(old);

	TIMER(updated);
	for (size_t i = 0; i < NumIter; i++)
	{
		for (size_t d = 0; d < NumData; d++)
		{
			const hotia::Interval& x = xs[d];
			//const hotia::Interval& y = ys[d];
			hotia::Interval res = hotia::Reciprocalv2(x);
			DoNotOptimize(res);
		}
	}
	STOP_LOG(updated);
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

double SpecialRand()
{
	static std::mt19937_64 gen{ std::random_device{}() };
	std::uniform_real_distribution<double> dist{ -10.0, 10.0 };
	std::uniform_real_distribution<float> fDist{ 0.0f, 1.0f };

	if (fDist(gen) < 0.1f) return 0.0;
	if (fDist(gen) < 0.1f) return -0.0;
	return dist(gen);
}

int main()
{
	static constexpr size_t NumData = 6'000;
	static constexpr size_t NumIter = 6'000;

	std::vector<hotia::Interval> data;
	std::uniform_real_distribution<double> dist{ -10.0, 10.0 };
	for (size_t d = 0; d < NumData; d++)
		data.push_back(hotia::Random(4, dist, false));

	TIMER(t);
	for (size_t i = 0; i < NumIter; i++)
	{
		for (const hotia::Interval& x : data)
		{
			hotia::Interval res = hotia::sqrt(x);
			DoNotOptimize(res);
		}
	}
	STOP_LOG(t);
}