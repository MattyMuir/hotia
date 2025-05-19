#include "../testutil.h"

#include <cmath>
#include <functional>
#include <limits>

#include <mpfr.h>
#define FTL_NO_MPFR
#include <flttestlib.h>

#include <ReferenceLambertW.h>
#include "../src/Utility/constants.h"

using IntervalFunc = hotia::Interval(*)(const hotia::Interval&);
using DoubleFunc = double(*)(double);
using BoundedFunc = std::pair<double, double>(*)(double);
using MpfrFunc = int(*)(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);

static constexpr double Infinity = std::numeric_limits<double>::infinity();

int SampleTest1D(IntervalFunc iFunc, BoundedFunc dFunc, double domainInf = -Infinity, double domainSup = Infinity,
	const std::vector<double>& special = { 0.0 }, size_t numIntervals = 100'000)
{
	// === Parameters ===
	static constexpr size_t NumSamples = 100;
	static constexpr size_t MaxSetSize = 4;
	// ==================

	static std::mt19937_64 gen{ std::random_device{}() };

	// Extend domain to check boundaries
	domainInf -= 1;
	domainSup += 1;

	SpecialDistribution<double> parentDist{ domainInf, domainSup, special, true };
	for (size_t intIdx = 0; intIdx < numIntervals; intIdx++)
	{
		// Generate random parent interval
		hotia::Interval parent = hotia::Random(MaxSetSize, parentDist);
		hotia::Interval parentRange = iFunc(parent);
		bool rangeEmpty = parentRange.IsEmpty();

		if (parent.IsEmpty())
		{
			if (!parentRange.IsEmpty())
				ERROR(std::format("Range should be empty, Parent:\n{}\nRange:\n{}", parent, parentRange));
			continue;
		}

		hotia::SampleDistribution<ReciprocalDistributionEx> sampleDist{ parent };

		for (size_t sampleIdx = 0; sampleIdx < NumSamples; sampleIdx++)
		{
			double sample = sampleDist(gen);
			auto[valLow, valHigh] = dFunc(sample);

			if (rangeEmpty && !std::isnan(valLow))
				ERROR(std::format("{}\n({})", parent, sample));

			if (std::isnan(valLow) && std::isfinite(sample) && parentRange.Def() == T)
				ERROR(std::format("{}\n({})", parent, sample));

			if (std::isnan(valLow))
				continue;

			// Check if sample is within range
			Trinary within = (parentRange == valLow) && (parentRange == valHigh);
			if (within == F)
				ERROR(std::format("Parent:\n{}\nParent Range:\n{}\n Sample:\n{}\n SampleValue:\n[{}, {}]", parent, parentRange, sample, valLow, valHigh));
		}
	}

	return 0;
}

template <MpfrFunc Func>
std::pair<double, double> FuncBounded(double x)
{
	// Initialize xMp
	mpfr_t xMp;
	mpfr_init2(xMp, 53);
	mpfr_set_d(xMp, x, MPFR_RNDN);

	// Evaluate function
	mpfr_t yMp;
	mpfr_init2(yMp, 53);
	int ternary = Func(yMp, xMp, MPFR_RNDD);
	double y = mpfr_get_d(yMp, MPFR_RNDD);

	// Free memory
	mpfr_clear(xMp);
	mpfr_clear(yMp);

	if (ternary == 0)
		return { y, y };
	if (ternary < 0)
		return { y, std::nextafter(y, Infinity) };
	
	throw;
}

template <DoubleFunc Func>
std::pair<double, double> FuncBounded(double x)
{
	double y = Func(x);
	return { y, y };
}

std::pair<double, double> UnaryMinus(double x)
{
	return { -x, -x };
}

hotia::Interval UnaryMinus(const hotia::Interval& x)
{
	return -x;
}

std::pair<double, double> MySign(double x)
{
	if (x == 0)
		return { 0, 0 };
	if (x > 0)
		return { 1.0, 1.0 };
	return { -1.0, -1.0 };
}

std::pair<double, double> MyAbs(double x)
{
	double y = std::abs(x);
	return { y, y };
}

static constexpr double NaN = std::numeric_limits<double>::quiet_NaN();
std::pair<double, double> MyLog(double x)
{
	if (x <= 0)
		return { NaN, NaN };
	return FuncBounded<mpfr_log>(x);
}

std::pair<double, double> MyLog2(double x)
{
	if (x <= 0)
		return { NaN, NaN };
	return FuncBounded<mpfr_log2>(x);
}

std::pair<double, double> MyLog10(double x)
{
	if (x <= 0)
		return { NaN, NaN };
	return FuncBounded<mpfr_log10>(x);
}

std::pair<double, double> MyGamma(double x)
{
	if (x <= 0 && round(x) == x)
		return { NaN, NaN };

	return FuncBounded<mpfr_gamma>(x);
}

std::pair<double, double> MyFactorial(double x)
{
	return MyGamma(x + 1);
}

std::pair<double, double> ReferenceLambertW0(double x)
{
	static ReferenceW evaluator;
	Interval res = evaluator.W0(x);
	return { res.inf, res.sup };
}

std::pair<double, double> ReferenceLambertWm1(double x)
{
	static ReferenceW evaluator;
	Interval res = evaluator.Wm1(x);
	return { res.inf, res.sup };
}

int main(int argc, char** argv)
{
	size_t testIdx;
	if (GetTestIndex(testIdx, argc, argv))
		return 1;

	switch (testIdx)
	{
	case 0: return SampleTest1D(UnaryMinus, UnaryMinus);
	case 1: return SampleTest1D(hotia::exp, FuncBounded<mpfr_exp>);
	case 2: return SampleTest1D(hotia::sqrt, FuncBounded<mpfr_sqrt>);
	case 3: return SampleTest1D(hotia::log, MyLog, 0, Infinity);
	case 4: return SampleTest1D(hotia::log2, MyLog2, 0, Infinity);
	case 5: return SampleTest1D(hotia::log10, MyLog10, 0, Infinity);
	case 6: return SampleTest1D(hotia::abs, MyAbs);
	case 7: return SampleTest1D(hotia::gamma, MyGamma, -200, Infinity, { -5, -4, -3, -2, -1, 0 });
	case 8: return SampleTest1D(hotia::factorial, MyFactorial, -200, Infinity, { -5, -4, -3, -2, -1, 0 });
	case 9: return SampleTest1D(hotia::erf, FuncBounded<mpfr_erf>);
	case 10: return SampleTest1D(hotia::erfc, FuncBounded<mpfr_erfc>);
	case 11: return SampleTest1D(hotia::floor, FuncBounded<floor>, -Infinity, Infinity, { -3, -2, -1, 0, 1, 2, 3 });
	case 12: return SampleTest1D(hotia::ceil, FuncBounded<ceil>, -Infinity, Infinity, { -3, -2, -1, 0, 1, 2, 3 });
	case 13: return SampleTest1D(hotia::round, FuncBounded<round>, -Infinity, Infinity, { -3, -2, -1, 0, 1, 2, 3 });
	case 14: return SampleTest1D(hotia::trunc, FuncBounded<trunc>, -Infinity, Infinity, { -3, -2, -1, 0, 1, 2, 3 });
	case 15: return SampleTest1D(hotia::sign, MySign);
	case 16: return SampleTest1D(hotia::sin, FuncBounded<mpfr_sin>);
	case 17: return SampleTest1D(hotia::cos, FuncBounded<mpfr_cos>);
	case 18: return SampleTest1D(hotia::tan, FuncBounded<mpfr_tan>);
	case 19: return SampleTest1D(hotia::asin, FuncBounded<mpfr_asin>, -1, 1);
	case 20: return SampleTest1D(hotia::acos, FuncBounded<mpfr_acos>, -1, 1);
	case 21: return SampleTest1D(hotia::atan, FuncBounded<mpfr_atan>);
	case 22: return SampleTest1D(hotia::sinh, FuncBounded<mpfr_sinh>);
	case 23: return SampleTest1D(hotia::cosh, FuncBounded<mpfr_cosh>);
	case 24: return SampleTest1D(hotia::tanh, FuncBounded<mpfr_tanh>);
	case 25: return SampleTest1D(hotia::asinh, FuncBounded<mpfr_asinh>);
	case 26: return SampleTest1D(hotia::acosh, FuncBounded<mpfr_acosh>, 1, Infinity);
	case 27: return SampleTest1D(hotia::atanh, FuncBounded<mpfr_atanh>, -1, 1);
	case 28: return SampleTest1D(hotia::LambertW0, ReferenceLambertW0, EM_UP, Infinity, { 0.0 });
	case 29: return SampleTest1D(hotia::LambertWM1, ReferenceLambertWm1, EM_UP, 0, { 0.0 });
	}
}