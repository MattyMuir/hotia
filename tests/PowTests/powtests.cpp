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

		if (xParent.IsEmpty() || yParent.IsEmpty())
		{
			if (!range.IsEmpty())
				ERROR(std::format("Range should be empty, xParent: {}\nyParent: {}\nRange:\n{}", xParent, yParent, range));
			continue;
		}

		hotia::SampleDistribution<ReciprocalDistributionEx> xSample{ xParent };
		hotia::SampleDistribution<ReciprocalDistributionEx> ySample{ yParent };
		hotia::IntSampleDistribution<ReciprocalDistributionEx> ySampleInt{ yParent };

		for (size_t sampleIdx = 0; sampleIdx < NumSamples; sampleIdx++)
		{
			// Choose random x coordinate
			double x0 = xSample(gen);
			
			// Choose random y coordinate
			if (x0 < 0 && ySampleInt.IsEmpty()) continue;
			double y0 = (x0 < 0) ? ySampleInt(gen) : ySample(gen);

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
	static constexpr size_t NumSamples = 1'000;
	std::vector<double> specialX{ -1, 0, 1 };
	std::vector<double> specialY{ -2, -1, 0, 1, 2 };
	SpecialDistribution<double> xDist{ 1, 10, specialX, true };
	SpecialDistribution<double> yDist{ 1, 10, specialY, true };
	// ==================

	for (size_t intIdx = 0; intIdx < NumIntervals; intIdx++)
	{
		hotia::Interval xParent = hotia::Random(4, xDist);
		hotia::Interval yParent = hotia::Random(4, yDist);

		hotia::SubsetDistribution<ReciprocalDistributionEx> xSubsetDist{ xParent };
		hotia::SubsetDistribution<ReciprocalDistributionEx> ySubsetDist{ yParent };

		hotia::Interval range = pow(xParent, yParent);
		hotia::Interval singleRange = hotia::ToSingle(range);

		for (size_t sampleIdx = 0; sampleIdx < NumSamples; sampleIdx++)
		{
			// Pick random subset
			hotia::Interval xSubset = xSubsetDist(gen);
			hotia::Interval ySubset = ySubsetDist(gen);

			hotia::Interval subrange = pow(xSubset, ySubset);

			if (!hotia::IsSubset(singleRange, subrange))
				ERROR(std::format("parent: x: {} y: {}\nsubset: x: {} y: {}\nrange: {}\nsubrange: {}", xParent, yParent, xSubset, ySubset, range, subrange));
		}
	}

	return 0;
}

int main(int argc, char** argv)
{
	size_t testIdx = 0;
	if (GetTestIndex(testIdx, argc, argv)) return 1;

	// Run test
	switch (testIdx)
	{
	case 0: return PowSampleTest();
	case 1: return PowSubsetTest();
	default: ERROR("Invalid argument")
	}
}