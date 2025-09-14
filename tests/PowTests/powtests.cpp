#include <string>
#include <vector>
#include <random>
#include <limits>
#include <span>

#define FTL_NO_MPFR
#include <flttestlib.h>

#include "../testutil.h"

double MyPow(double x, double y)
{
	if (x == 0 && y <= 0) return std::numeric_limits<double>::quiet_NaN();

	return std::pow(x, y);
}

int PowSampleTest()
{
	static std::mt19937_64 gen{ std::random_device{}() };

	// === Parameters ===
	static constexpr size_t NumIntervals = 100'000;
	static constexpr size_t NumSamples = 100;
	std::vector<double> specialX{ -1, 0, 1 };
	std::vector<double> specialY{ -1, 0, 1, 2 };
	SpecialDistribution<double> xDist{ -INFINITY, INFINITY, specialX, true };
	SpecialDistribution<double> yDist{ -INFINITY, INFINITY, specialY, true };
	// ==================

	for (size_t intIdx = 0; intIdx < NumIntervals; intIdx++)
	{
		hotia::Interval xParent = hotia::Random(4, xDist);
		hotia::Interval yParent = hotia::Random(4, yDist);
		hotia::Interval range = pow(xParent, yParent);

		hotia::SampleDistribution<ReciprocalDistributionEx> xSample{ xParent };
		hotia::SampleDistribution<ReciprocalDistributionEx> ySample{ yParent };
		hotia::IntSampleDistribution<ReciprocalDistributionEx> ySampleInt{ yParent };

		for (size_t sampleIdx = 0; sampleIdx < NumSamples; sampleIdx++)
		{
			// Choose random x coordinate
			double x0 = xSample(gen);
			
			// Choose random y coordinate
			double y0;
			if (x0 < 0)
			{
				if (ySampleInt.IsEmpty()) continue;
				y0 = ySampleInt(gen);
			}
			else y0 = ySample(gen);

			// Evaluate function
			double z0 = MyPow(x0, y0);
			if (std::isnan(z0)) continue;

			// Check if sample is within range
			Trinary within = (range == z0);
			if (within == F) ERROR(std::format("{}\n{}\n({}, {})", xParent, yParent, x0, y0));
		}
	}

	return 0;
}

int PowSubsetTest()
{
	static std::mt19937_64 gen{ std::random_device{}() };

	// === Parameters ===
	static constexpr size_t NumIntervals = 1'000;
	static constexpr size_t NumSamples = 1000;
	std::vector<double> specialX{ -1, 0, 1 };
	std::vector<double> specialY{ -1, 0, 1, 2 };
	SpecialDistribution<double> xDist{ -INFINITY, INFINITY, specialX, true };
	SpecialDistribution<double> yDist{ -INFINITY, INFINITY, specialY, true };
	// ==================

	for (size_t intIdx = 0; intIdx < NumIntervals; intIdx++)
	{
		hotia::Interval xParent{ xDist(gen) };
		hotia::Interval yParent{ yDist(gen) };

		hotia::Interval range = pow(xParent, yParent);
		hotia::Interval singleRange = hotia::ToSingle(range);

		for (size_t sampleIdx = 0; sampleIdx < NumSamples; sampleIdx++)
		{
			// Pick random subset
			/*
			double x0 = RandomBetween(xInf, xSup, specialX);
			double x1 = RandomBetween(xInf, xSup, specialX);
			double y0 = RandomBetween(yInf, ySup, specialY);
			double y1 = RandomBetween(yInf, ySup, specialY);

			double xsInf = std::min(x0, x1);
			double xsSup = std::max(x0, x1);
			double ysInf = std::min(y0, y1);
			double ysSup = std::max(y0, y1);

			static constexpr double Infinity = std::numeric_limits<double>::infinity();
			if (xsInf == Infinity) xsInf = std::numeric_limits<double>::max();
			if (xsSup == -Infinity) xsSup = std::numeric_limits<double>::lowest();
			if (ysInf == Infinity) ysInf = std::numeric_limits<double>::max();
			if (ysSup == -Infinity) ysSup = std::numeric_limits<double>::lowest();

			hotia::Interval xs{ xsInf, xsSup };
			hotia::Interval ys{ ysInf, ysSup };

			hotia::Interval subrange = pow(xs, ys);

			if (!hotia::IsSubset(singleRange, subrange)) ERROR(std::format("{}\n{}\n{}\n{}", xi, yi, xs, ys));
			*/
		}
	}

	return 0;
}

int main(int argc, char** argv)
{
	size_t testIdx;
	if (GetTestIndex(testIdx, argc, argv) == 1)
		return 1;

	// Run test
	switch (testIdx)
	{
	case 0: return PowSampleTest();
	case 1: return PowSubsetTest();
	default: ERROR("Invalid argument")
	}
}