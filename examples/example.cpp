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
	static constexpr size_t Iter = 10'000;

	// Prepare data
	std::uniform_real_distribution<double> dist{ -10, 10 };
	std::vector<hotia::Interval> data;
	for (size_t i = 0; i < DataNum; i++)
		data.push_back(hotia::RandomClean(1, dist));

	// Test
	hotia::Interval c{ 0.0, 0.0 };

	TIMER(t);
	for (size_t iter = 0; iter < Iter; iter++)
	{
		for (size_t i = 0; i < DataNum - 1; i++)
			c = pow(data[i], data[i + 1]);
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
		hotia::Interval fast = hotia::Reduce(set.infs, set.sups, set.def.data(), set.allDef, set.allCont, set.intNum);

		if (!hotia::EqualRepresentation(naive, fast))
		{
			std::cout << "Error :( " << set.intNum << '\n';
		}
	}
}

double MyPow(double x, double y)
{
	if (x == 0 && y <= 0)
		return std::numeric_limits<double>::quiet_NaN();

	return std::pow(x, y);
}

double RandomDouble(double low, double high)
{
	static std::mt19937_64 gen{ std::random_device{}() };
	static std::uniform_real_distribution<float> chance{ 0.0f, 1.0f };
	std::uniform_real_distribution<double> dist{ low, high };

	if (low <= 0 && high >= 0)
		if (chance(gen) < 0.2f)
			return 0.0;

	return dist(gen);
}

std::pair<double, double> RandomPair(double low, double high)
{
	double v1 = RandomDouble(low, high);
	double v2 = RandomDouble(low, high);
	return { std::min(v1, v2), std::max(v1, v2) };
}

int main()
{
	static constexpr size_t NumSamples = 10'000;

#if 1
	std::cout << "Running\n";
	for (;;)
	{
		auto [xInf, xSup] = RandomPair(0, 5);
		auto [yInf, ySup] = RandomPair(-5, 5);

		hotia::Interval xi{ xInf, xSup };
		hotia::Interval yi{ yInf, ySup };

		hotia::Interval range = pow(xi, yi);

		for (size_t i = 0; i < NumSamples; i++)
		{
			double x = RandomDouble(xInf, xSup);
			double y = RandomDouble(yInf, ySup);

			double z = MyPow(x, y);
			if (std::isnan(z))
			{
				if (range.Def() == T)
					std::cout << "Property error\n";
				continue;
			}

			Trinary eq = (range == z);
			if (eq == F)
			{
				std::cout << std::format("x: [{}, {}]  y: [{}, {}]\n", xInf, xSup, yInf, ySup);
				std::cout << std::format("({}, {})\n", x, y);
			}		
		}
	}
#endif
}