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
		xs.push_back(hotia::Random(1, dist, true));
		ys.push_back(hotia::Random(1, dist, true));
	}

	TIMER(old);
	for (size_t i = 0; i < NumIter; i++)
	{
		for (size_t d = 0; d < NumData; d++)
		{
			const hotia::Interval& x = xs[d];
			const hotia::Interval& y = ys[d];
			hotia::Interval res = div(x, y);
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
			const hotia::Interval& y = ys[d];
			hotia::Interval res = div1(x, y);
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
	//SpeedTest();
	//return 0;

	static std::mt19937_64 gen{ std::random_device{}() };

	std::cout << "Testing...\n";
	for (;;)
	{
		double xInf = SpecialRand();
		double xSup = SpecialRand();
		double yInf = SpecialRand();
		double ySup = SpecialRand();
		if (xInf > xSup) std::swap(xInf, xSup);
		if (yInf > ySup) std::swap(yInf, ySup);

		if (yInf == 0 && ySup == 0) continue;

		hotia::Interval xParent{ xInf, xSup };
		hotia::Interval yParent{ yInf, ySup };
		hotia::Interval parent = div1(xParent, yParent);

		std::uniform_real_distribution<double> xDist{ xInf, xSup };
		std::uniform_real_distribution<double> yDist{ yInf, ySup };

		for (size_t i = 0; i < 1000; i++)
		{
			double x = xDist(gen);
			double y = yDist(gen);
			double z = x / y;
			if (std::isnan(z) && parent.Def() != T) continue;
			if ((parent == z) != F) continue;

			std::cout << std::format("x: {:sn}\n", xParent);
			std::cout << std::format("y: {:sn}\n", yParent);
			std::cout << std::format("z: {:sn}\n", parent);
			return -1;
		}
	}
}