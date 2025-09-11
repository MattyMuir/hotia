#include "logab.h"

#include <limits>

#include "../Sleef/hotiasleef.h"

#include "../Utility/macros.h"
#include "../Utility/domain.h"
#include "../Reduction/reduction.h"
#include "../Reduction/reduce4.h"
#include "../Interleave/interleave.h"
#include "../Interleave/binaryinterleave.h"
#include "../Pairwise/pairwise42.h"
#include "../Pairwise/pairwiseminmax.h"
#include "../Utility/extract.h"
#include "../Utility/nudge.h"
#include "../Utility/compress.h"
#include "../Utility/PackPair.h"

namespace hotia
{

struct LogSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_logd4_u35avx2(x);
	}
};

struct LogBoundsSimd
{
	PackPair operator()(__m256d bInfLog, __m256d bSupLog, __m256d xInfLog, __m256d xSupLog) const
	{
		// Constants
		static constexpr double Infinity = std::numeric_limits<double>::infinity();
		__m256d zero = _mm256_setzero_pd();

		// Comparisons
		__m256d bInfEQ = _mm256_cmp_pd(bInfLog, zero, EQUAL);
		__m256d bInfGT = _mm256_cmp_pd(bInfLog, zero, GREATER);

		__m256d bSupLE = _mm256_cmp_pd(bSupLog, zero, LESS_EQUAL);
		__m256d bSupEQ = _mm256_cmp_pd(bSupLog, zero, EQUAL);

		__m256d xInfLT = _mm256_cmp_pd(xInfLog, zero, LESS);
		__m256d xInfGE = _mm256_cmp_pd(xInfLog, zero, GREATER_EQUAL);

		__m256d xSupLE = _mm256_cmp_pd(xSupLog, zero, LESS_EQUAL);
		__m256d xSupGT = _mm256_cmp_pd(xSupLog, zero, GREATER);

		// Calculate new infs
		__m256d infNumer = _mm256_blendv_pd(xInfLog, xSupLog, bSupLE);
		__m256d useBi1 = _mm256_or_pd(_mm256_and_pd(bInfGT, xInfLT), xSupLE);
		__m256d infDenom = _mm256_blendv_pd(bSupLog, bInfLog, useBi1);
		__m256d newInfs = _mm256_div_pd(infNumer, infDenom);

		// Calculate new sups
		__m256d supNumer = _mm256_blendv_pd(xSupLog, xInfLog, bSupLE);
		__m256d useBi2 = _mm256_or_pd(_mm256_and_pd(bInfGT, xSupGT), xInfGE);
		__m256d supDenom = _mm256_blendv_pd(bSupLog, bInfLog, useBi2);
		__m256d newSups = _mm256_div_pd(supNumer, supDenom);

		// Add -Infinity
		__m256d addNegInfty = _mm256_and_pd(bSupEQ, xSupGT);
		addNegInfty = _mm256_or_pd(addNegInfty, _mm256_and_pd(bInfEQ, xInfLT));
		newInfs = _mm256_blendv_pd(newInfs, _mm256_set1_pd(-Infinity), addNegInfty);

		// Add +Infinity
		__m256d addPosInfty = _mm256_and_pd(bSupEQ, xInfLT);
		addPosInfty = _mm256_or_pd(addPosInfty, _mm256_and_pd(bInfEQ, xSupGT));
		newSups = _mm256_blendv_pd(newSups, _mm256_set1_pd(Infinity), addPosInfty);

		// Make interval [0, 0] if x = 1
		__m256d allZero = _mm256_and_pd(xInfGE, xSupLE);
		newInfs = _mm256_blendv_pd(newInfs, zero, allZero);
		newSups = _mm256_blendv_pd(newSups, zero, allZero);

		// Turn -0.0 into 0.0
		__m256d infZero = _mm256_cmp_pd(newInfs, zero, EQUAL);
		newInfs = _mm256_blendv_pd(newInfs, zero, infZero);

		__m256d supZero = _mm256_cmp_pd(newSups, zero, EQUAL);
		newSups = _mm256_blendv_pd(newSups, zero, supZero);

		// Nudging
		static constexpr double NudgeFactor = 7.771561172376096e-16;
		newInfs = MulPrevPZ(NudgeFactor, newInfs);
		newSups = MulNextPZ(NudgeFactor, newSups);

		return { newInfs, newSups };
	}
};

struct SplitBoundsSimd
{
	PackPair operator()(__m256d bInfLog, __m256d bSupLog, __m256d xInfLog, __m256d xSupLog) const
	{
		// Constants
		__m256d zero = _mm256_setzero_pd();

		// Comparisons
		__m256d xInfLE = _mm256_cmp_pd(xInfLog, zero, LESS_EQUAL);
		__m256d xSupGE = _mm256_cmp_pd(xSupLog, zero, GREATER_EQUAL);
		__m256d bUndefined = _mm256_and_pd(IsNegInfinity(bInfLog), IsNegInfinity(bSupLog));
		__m256d xUndefined = _mm256_and_pd(IsNegInfinity(xInfLog), IsNegInfinity(xSupLog));
		__m256d undefined = _mm256_or_pd(bUndefined, xUndefined);

		// Calculate splitSups
		__m256d supNumer = _mm256_blendv_pd(xInfLog, xSupLog, xInfLE);
		__m256d supDenom = _mm256_blendv_pd(bInfLog, bSupLog, xInfLE);
		__m256d splitSups = _mm256_div_pd(supNumer, supDenom);

		// Calculate splitInfs
		__m256d infNumer = supNumer;
		__m256d infDenom = _mm256_blendv_pd(bSupLog, bInfLog, xInfLE);
		__m256d splitInfs = _mm256_div_pd(infNumer, infDenom);

		// Add 0 for non splitting intervals
		__m256d noSplit = _mm256_and_pd(xInfLE, xSupGE);
		splitSups = _mm256_blendv_pd(splitSups, zero, noSplit);
		splitInfs = _mm256_blendv_pd(splitInfs, zero, noSplit);

		// For undefined intervals, blend in min/max invariants
		// if all results are undefined, this will cause garbage output, but it will be thrown away by Reduce anyway
		__m256d infinity = _mm256_set1_pd(INFINITY);
		__m256d negInfinity = _mm256_set1_pd(-INFINITY);
		splitInfs = _mm256_blendv_pd(splitInfs, infinity, undefined);
		splitSups = _mm256_blendv_pd(splitSups, negInfinity, undefined);

		// Nudging
		static constexpr double NudgeFactor = 7.771561172376096e-16;
		splitInfs = MulPrevPZ(NudgeFactor, splitInfs);
		splitSups = MulNextPZ(NudgeFactor, splitSups);

		return { splitInfs, splitSups };
	}
};

Interval log(const Interval& b, const Interval& x)
{
	HANDLE_EMPTY2(b, x);
	DISPATCH_SCALAR2(log, b, x);

	// Property tracking
	auto [bDefInfs, bDefSups] = IntervalAbove(b.infs, b.sups, 0.0);
	auto [xDefInfs, xDefSups] = IntervalAbove(x.infs, x.sups, 0.0);
	bDefInfs = _mm256_andnot_pd(IntervalContains(b.infs, b.sups, 1.0), bDefInfs);
	bDefSups = _mm256_andnot_pd(IntervalEquals(b.infs, b.sups, 1.0), bDefSups);
	auto bDef = PackToTrinaries(bDefInfs, bDefSups);
	auto xDef = PackToTrinaries(xDefInfs, xDefSups);
	bDef = Trinary::AndArray(bDef, b.def);
	xDef = Trinary::AndArray(xDef, x.def);

	bool newAllDef = b.allDef && x.allDef && SIZED_ALL(bDefInfs, b.intNum) && SIZED_ALL(xDefInfs, x.intNum);
	bool newAllCont = b.allCont && x.allCont;

	// Clamp above zero
	__m256d zero = _mm256_setzero_pd();
	__m256d bInfClamp = _mm256_max_pd(b.infs, zero);
	__m256d bSupClamp = _mm256_max_pd(b.sups, zero);
	__m256d xInfClamp = _mm256_max_pd(x.infs, zero);
	__m256d xSupClamp = _mm256_max_pd(x.sups, zero);

	// Compute logs
	__m256d bInfLog, bSupLog, xInfLog, xSupLog;
	BinaryInterleave<LogSimd>(&bInfLog, &bSupLog, &xInfLog, &xSupLog, bInfClamp, bSupClamp, xInfClamp, xSupClamp, b.intNum, x.intNum);

	// Determine splitting intervals
	__m256d one = _mm256_set1_pd(1.0);
	__m256d infBelowOne = _mm256_cmp_pd(b.infs, one, LESS);
	__m256d supAboveOne = _mm256_cmp_pd(b.sups, one, GREATER);
	__m256d splitMask = _mm256_and_pd(infBelowOne, supAboveOne);
	uint32_t splitBitMask = _mm256_movemask_pd(splitMask);
	uint32_t bContainerMask = (1 << b.intNum) - 1;
	splitBitMask &= bContainerMask;

	// ===== Non-Splitting Intervals =====
	uint32_t noSplitBitMask = ~splitBitMask & bContainerMask;
	size_t noSplitNum = std::popcount(noSplitBitMask);

	__m256d newInfs[4], newSups[4];
	std::array<Trinary, 4> noSplitBDef;
	if (noSplitNum)
	{
		// Extract non-splitting intervals from base
		__m256d noSplitBInfLog, noSplitBSupLog;
		CompressInterval(&noSplitBInfLog, &noSplitBSupLog, &noSplitBDef, bInfLog, bSupLog, bDef, noSplitBitMask);

		// Compute bounds of non-splitting intervals
		Pairwise42<LogBoundsSimd>(newInfs, newSups, noSplitBInfLog, noSplitBSupLog, xInfLog, xSupLog, noSplitNum, x.intNum);
	}

	// ===== Splitting Intervals =====
	size_t splitNum = std::popcount(splitBitMask);

	double splitSup, splitInf;
	std::array<Trinary, 4> splitBDef;
	if (splitNum)
	{
		newAllCont = false;

		// Extract splitting intervals from base
		__m256d splitBInfLog, splitBSupLog;
		CompressInterval(&splitBInfLog, &splitBSupLog, &splitBDef, bInfLog, bSupLog, bDef, splitBitMask);

		// Compute splitting endpoints
		std::tie(splitInf, splitSup) = PairwiseMinMax<SplitBoundsSimd>(splitBInfLog, splitBSupLog, xInfLog, xSupLog, splitNum, x.intNum);

		// Insert splitting results into newInfs and newSups
		static constexpr double Infinity = std::numeric_limits<double>::infinity();
		size_t firstInsertIdx = noSplitNum * x.intNum;
		size_t secondInsertIdx = firstInsertIdx + 1;
		EXTRACT(newInfs[firstInsertIdx / 4], firstInsertIdx % 4) = -Infinity;
		EXTRACT(newSups[firstInsertIdx / 4], firstInsertIdx % 4) = splitSup;

		EXTRACT(newInfs[secondInsertIdx / 4], secondInsertIdx % 4) = splitInf;
		EXTRACT(newSups[secondInsertIdx / 4], secondInsertIdx % 4) = Infinity;
	}

	size_t newNum = noSplitNum * x.intNum + ((splitNum) ? 2 : 0);

	// Property tracking for non-splitting intervals
	std::array<Trinary, 16> newDef;
	size_t writeIdx = 0;
	for (size_t bIdx = 0; bIdx < noSplitNum; bIdx++)
		for (size_t xIdx = 0; xIdx < x.intNum; xIdx++)
			newDef[writeIdx++] = noSplitBDef[bIdx] && xDef[xIdx];

	// Property tracking for splitting intervals
	Trinary splitDef = F;
	for (size_t bIdx = 0; bIdx < splitNum; bIdx++)
		for (size_t xIdx = 0; xIdx < x.intNum; xIdx++)
			splitDef = Trinary::AndOr(splitDef, splitBDef[bIdx] && xDef[xIdx]);

	if (splitNum)
	{
		newDef[writeIdx] = splitDef;
		newDef[writeIdx + 1] = splitDef;
	}

	return Reduce(newInfs, newSups, newDef, newAllDef, newAllCont, newNum);
}

Interval log(double b, const Interval& x)
{
	// Special values
	if (b == 2.0) return log2(x);
	if (b == 10.0) return log10(x);
	if (b <= 0.0) return Interval::Empty();

	HANDLE_EMPTY(x);

	// Determine properties
	__m256d zero = _mm256_setzero_pd();
	__m256d defInfs = _mm256_cmp_pd(x.infs, zero, GREATER);
	__m256d defSups = _mm256_cmp_pd(x.sups, zero, GREATER);
	std::array<Trinary, 4> newDef = PackToTrinaries(defInfs, defSups);

	// Clamp above 0
	__m256d clampedInfs = _mm256_max_pd(x.infs, zero);
	__m256d clampedSups = _mm256_max_pd(x.sups, zero);

	// Compute logs
	__m256d newInfs, newSups;
	UnaryInterleave<LogSimd>(&newInfs, &newSups, clampedInfs, clampedSups, x.intNum);

	// Divide by base
	double logB = Sleef_log_u35(b);
	__m256d logBPack = _mm256_set1_pd(logB);
	newInfs = _mm256_div_pd(newInfs, logBPack);
	newSups = _mm256_div_pd(newSups, logBPack);

	// Nudging
	static constexpr double NudgeFactor = 7.771561172376096e-16;
	newInfs = MulPrevPZ(NudgeFactor, newInfs);
	newSups = MulNextPZ(NudgeFactor, newSups);

	bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);
	return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
}

Interval log(const Interval& b, double x)
{
	HANDLE_EMPTY(b);
	if (x <= 0.0) return Interval::Empty();

	// Compute log x
	double logX = Sleef_log_u35(x);
	__m256d logXPack = _mm256_set1_pd(logX);

	// Compute 1 / log(b)
	Interval res = Reciprocal(LogImpl(b, false));

	// Multiply
	if (x < 1.0) std::swap(res.infs, res.sups);

	res.infs = _mm256_mul_pd(res.infs, logXPack);
	res.sups = _mm256_mul_pd(res.sups, logXPack);

	// Nudging
	static constexpr double NudgeFactor = 7.771561172376096e-16;
	res.infs = MulPrevPZ(NudgeFactor, res.infs);
	res.sups = MulNextPZ(NudgeFactor, res.sups);

	return res;
}

} // End namespace hotia