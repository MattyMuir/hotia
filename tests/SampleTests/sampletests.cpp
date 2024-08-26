#include "../testutil.h"

#include <cmath>
#include <functional>

using IntervalFunc = hotia::Interval(*)(const hotia::Interval&);
using DoubleFunc = double(*)(double);

int SampleTest1D(IntervalFunc iFunc, DoubleFunc dFunc, const std::vector<double>& special = {0.0})
{
	// === Parameters ===
	static constexpr size_t NumIntervals = 100'000;
	static constexpr size_t NumSamples = 100;
	// ==================

	for (size_t intIdx = 0; intIdx < NumIntervals; intIdx++)
	{
		// Generate random parent interval
		hotia::Interval parent = hotia::RandomSpecial(4, special);
		hotia::Interval parentRange = iFunc(parent);
		bool rangeEmpty = parentRange.IsEmpty();

		if (parent.IsEmpty())
		{
			if (!parentRange.IsEmpty())
				ERROR(std::format("Range should be empty, Parent:\n{}\nRange:\n{}", parent, parentRange));
			continue;
		}

		for (size_t sampleIdx = 0; sampleIdx < NumSamples; sampleIdx++)
		{
			double sample = hotia::RandomSample(parent);
			double sampleValue = dFunc(sample);

			if (rangeEmpty && !std::isnan(sampleValue))
				ERROR(std::format("{}\n({})", parent, sample));

			if (std::isnan(sampleValue) && parentRange.Def() == T)
				ERROR(std::format("{}\n({})", parent, sample));

			if (std::isnan(sampleValue))
				continue;

			// Check if sample is within range
			Trinary within = (parentRange == sampleValue);
			if (within == F)
				ERROR(std::format("Parent:\n{}\nParent Range:\n{}\n Sample:\n{}\n SampleValue:\n{}", parent, parentRange, sample, sampleValue));
		}
	}

	return 0;
}

double UnaryMinus(double x)
{
	return -x;
}

hotia::Interval UnaryMinus(const hotia::Interval& x)
{
	return -x;
}

double factorial(double x)
{
	return std::tgamma(x + 1);
}

double sign(double x)
{
	if (x == 0)
		return 0;
	if (x > 0)
		return 1.0;
	return -1.0;
}

int main(int argc, char** argv)
{
	size_t testIdx;
	if (GetTestIndex(testIdx, argc, argv) == 1)
		return 1;

	switch (testIdx)
	{
	case 0: return SampleTest1D(UnaryMinus, UnaryMinus);
	case 1: return SampleTest1D(hotia::exp, exp);
	case 2: return SampleTest1D(hotia::sqrt, sqrt);
	case 3: return SampleTest1D(hotia::log, log);
	case 4: return SampleTest1D(hotia::log2, log2);
	case 5: return SampleTest1D(hotia::log10, log10);
	case 6: return SampleTest1D(hotia::abs, abs);
	case 7: return SampleTest1D(hotia::gamma, tgamma);
	case 8: return SampleTest1D(hotia::factorial, factorial);
	case 9: return SampleTest1D(hotia::erf, erf);
	case 10: return SampleTest1D(hotia::erfc, erfc);
	case 11: return SampleTest1D(hotia::floor, floor);
	case 12: return SampleTest1D(hotia::ceil, ceil);
	case 13: return SampleTest1D(hotia::round, round);
	case 14: return SampleTest1D(hotia::trunc, trunc);
	case 15: return SampleTest1D(hotia::sign, sign);
	case 16: return SampleTest1D(hotia::sin, sin);
	case 17: return SampleTest1D(hotia::cos, cos);
	case 18: return SampleTest1D(hotia::tan, tan);
	case 19: return SampleTest1D(hotia::asin, asin);
	case 20: return SampleTest1D(hotia::acos, acos);
	case 21: return SampleTest1D(hotia::atan, atan);
	case 22: return SampleTest1D(hotia::sinh, sinh);
	case 23: return SampleTest1D(hotia::cosh, cosh);
	case 24: return SampleTest1D(hotia::tanh, tanh);
	case 25: return SampleTest1D(hotia::asinh, asinh);
	case 26: return SampleTest1D(hotia::acosh, acosh);
	case 27: return SampleTest1D(hotia::atanh, atanh);
	case 28: return SampleTest1D(hotia::LambertW0, hotia::LambertW0);
	case 29: return SampleTest1D(hotia::LambertWM1, hotia::LambertWM1);
	}
}