#include "logab.h"

#include <limits>

#define SLEEF_STATIC_LIBS
#include <sleef.h>

#include "../Utility/macros.h"
#include "../Utility/domain.h"
#include "../Reduction/reduction.h"
#include "../Interleave/binaryinterleave.h"
#include "../Pairwise/pairwise4.h"
#include "../Pairwise/pairwiseminmax.h"
#include "../Utility/extract.h"
#include "../Utility/nudge.h"

namespace hotia
{

struct PackPair
{
	__m256d inf, sup;
};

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
		static constexpr uint64_t NudgeFactor = std::bit_cast<uint64_t>(3.3306690738754696e-16);
		newInfs = MulPrev<NudgeFactor>(newInfs);
		newSups = MulNext<NudgeFactor>(newSups);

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

		// Nudging
		static constexpr uint64_t NudgeFactor = std::bit_cast<uint64_t>(3.3306690738754696e-16);
		splitInfs = MulPrev<NudgeFactor>(splitInfs);
		splitSups = MulNext<NudgeFactor>(splitSups);

		return { splitInfs, splitSups };
	}
};

std::pair<double, double> GetRange(double bInf, double bSup, double xInf, double xSup,
	double bInfLog, double bSupLog, double xInfLog, double xSupLog)
{
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	bool useBi;

	// Calculate inf
	double infNumer = (bSup <= 1.0) ? xSupLog : xInfLog;
	useBi = (xSup <= 1.0) || ((bInf > 1.0) && (xInf < 1.0));
	double infDenom = (useBi) ? bInfLog : bSupLog;
	double newInf = infNumer / infDenom;

	// Calculate sup
	double supNumer = (bInf >= 1.0) ? xSupLog : xInfLog;
	useBi = (xInf >= 1.0) || ((bInf > 1.0) && (xSup > 1.0));
	double supDenom = (useBi) ? bInfLog : bSupLog;
	double newSup = supNumer / supDenom;

	// Add -Infinity
	if (bInf < 1.0 && bSup > 1.0) newInf = -Infinity;
	if (bSup == 1.0 && xSup > 1.0) newInf = -Infinity;
	if (bInf == 1.0 && xInf < 1.0) newInf = -Infinity;

	// Add +Infinity
	if (bInf < 1.0 && bSup > 1.0) newSup = Infinity;
	if (bSup == 1.0 && xInf < 1.0) newSup = Infinity;
	if (bInf == 1.0 && xSup > 1.0) newSup = Infinity;

	// Turn -0.0 into 0.0
	if (newInf == 0.0) newInf = 0.0;
	if (newSup == 0.0) newSup = 0.0;

	return { newInf, newSup };
}

Interval log(const Interval& b, const Interval& x)
{
	// Determine resulting domains of b and x
	__m256d zero = _mm256_setzero_pd();
	__m256d bDefInfs = _mm256_cmp_pd(b.infs, zero, GREATER);
	__m256d bDefSups = _mm256_cmp_pd(b.sups, zero, GREATER);
	__m256d xDefInfs = _mm256_cmp_pd(x.infs, zero, GREATER);
	__m256d xDefSups = _mm256_cmp_pd(x.sups, zero, GREATER);

	// Make TF if b contains one
	__m256d one = _mm256_set1_pd(1.0);
	__m256d infBelowOne = _mm256_cmp_pd(b.infs, one, LESS_EQUAL);
	__m256d supAboveOne = _mm256_cmp_pd(b.sups, one, GREATER_EQUAL);
	__m256d containsOne = _mm256_and_pd(infBelowOne, supAboveOne);
	bDefInfs = _mm256_andnot_pd(containsOne, bDefInfs);

	// Make F if b = 1
	__m256d infIsOne = _mm256_cmp_pd(b.infs, one, EQUAL);
	__m256d supIsOne = _mm256_cmp_pd(b.sups, one, EQUAL);
	__m256d bIsOne = _mm256_and_pd(infIsOne, supIsOne);
	bDefSups = _mm256_andnot_pd(bIsOne, bDefSups);

	// Convert to trinaries
	auto bDef = PackToTrinaries(bDefInfs, bDefSups);
	auto xDef = PackToTrinaries(xDefInfs, xDefSups);

	// AND with original def
	bDef = Trinary::AndArray(bDef, b.def);
	xDef = Trinary::AndArray(xDef, x.def);

	bool newAllDef = x.allDef;
	bool newAllCont = x.allCont;

	// Clamp infs above zero
	__m256d clampedbInfs = _mm256_max_pd(b.infs, zero);
	__m256d clampedxInfs = _mm256_max_pd(x.infs, zero);

	STOREN(clampedbInfs, bInfs);
	STOREN(b.sups, bSups);
	STOREN(clampedxInfs, xInfs);
	STOREN(x.sups, xSups);

	static constexpr double Infinity = std::numeric_limits<double>::infinity();

	// Compute values
	size_t writeIdx = 0;
	double newInfs[16], newSups[16];
	std::array<Trinary, 16> newDef;
	bool hadSplits = false;
	double splitNegSup = -Infinity, splitPosInf = Infinity;
	Trinary splitDef = F;
	for (size_t bIdx = 0; bIdx < b.intNum; bIdx++)
	{
		for (size_t xIdx = 0; xIdx < x.intNum; xIdx++)
		{
			Trinary def = bDef[bIdx] && xDef[xIdx];
			newAllDef &= def.Inf();
			if (def == F) continue;

			// Compute logs
			double logbInf = std::log(bInfsMem[bIdx]);
			double logbSup = std::log(bSupsMem[bIdx]);
			double logxInf = std::log(xInfsMem[xIdx]);
			double logxSup = std::log(xSupsMem[xIdx]);

			if (bInfsMem[bIdx] < 1.0 && bSupsMem[bIdx] > 1.0) // Splitting
			{
				newAllCont = false;

				if (xInfsMem[bIdx] <= 1.0 && xSupsMem[bIdx] >= 1.0)
				{
					// [-Inf, Inf] interval
					newInfs[writeIdx] = -Infinity;
					newSups[writeIdx] = Infinity;
					newDef[writeIdx] = def;
					writeIdx++;
				}
				else
				{
					hadSplits = true;
					splitDef = Trinary::AndOr(splitDef, def);

					double maxNeg = (xSupsMem[xIdx] < 1.0) ? (logxSup / logbSup) : (logxInf / logbInf);
					splitNegSup = std::max(splitNegSup, maxNeg);

					double minPos = (xSupsMem[xIdx] < 1.0) ? (logxSup / logbInf) : (logxInf / logbSup);
					splitPosInf = std::min(splitPosInf, minPos);
				}
			}
			else // Not splitting
			{
				double newInf = (bSupsMem[bIdx] <= 1.0) ? logxSup : logxInf;
				bool useLogbInf = (xSupsMem[xIdx] <= 1.0) || (bInfsMem[bIdx] > 1.0) && !(xInfsMem[xIdx] > 1.0);
				newInf /= (useLogbInf) ? logbInf : logbSup;

				double newSup = (bSupsMem[bIdx] > 1.0) ? logxSup : logxInf;
				useLogbInf = (xInfsMem[xIdx] >= 1.0) || (bInfsMem[bIdx] > 1.0) && !(xSupsMem[xIdx] < 1.0);
				newSup /= (useLogbInf) ? logbInf : logbSup;

				// newInf = -Infinity
				if (bSupsMem[bIdx] == 1.0 && xSupsMem[xIdx] > 1.0) newInf = -Infinity;
				if (bInfsMem[bIdx] == 1.0 && xInfsMem[xIdx] < 1.0) newInf = -Infinity;

				// newSup = Infinity
				if (bSupsMem[bIdx] == 1.0 && xInfsMem[xIdx] < 1.0) newSup = Infinity;
				if (bInfsMem[bIdx] == 1.0 && xSupsMem[xIdx] > 1.0) newSup = Infinity;

				// Write to array
				newInfs[writeIdx] = newInf;
				newSups[writeIdx] = newSup;
				newDef[writeIdx] = def;
				writeIdx++;
			}
		}
	}

	// Insert splitting intervals
	if (hadSplits)
	{
		newInfs[writeIdx] = -Infinity;
		newSups[writeIdx] = splitNegSup;
		newDef[writeIdx] = splitDef;
		writeIdx++;

		newInfs[writeIdx] = splitPosInf;
		newSups[writeIdx] = Infinity;
		newDef[writeIdx] = splitDef;
		writeIdx++;
	}

	if (writeIdx == 0) return Interval::Empty();

	// Load to packs
	__m256d newInfsPacks[4], newSupsPacks[4];
	for (size_t i = 0; i < 4; i++)
	{
		newInfsPacks[i] = _mm256_loadu_pd(newInfs + i * 4);
		newSupsPacks[i] = _mm256_loadu_pd(newSups + i * 4);
	}

	return Reduce(newInfsPacks, newSupsPacks, newDef.data(), newAllDef, newAllCont, writeIdx);
}

static inline __m256i BytesToPack(uint64_t bytesInt)
{
	__m128i bytes = _mm_cvtsi64_si128(bytesInt);
	__m256i bytesExt = _mm256_cvtepi8_epi32(bytes);
	return bytesExt;
}

static inline __m256i GetCompressPerm(uint32_t mask)
{
	// Extend each bit in mask to fill two bytes
	uint64_t extMask = _pdep_u64(mask, 0x00'01'00'01'00'01'00'01) * 65535;

	// Calculate perm
	const uint64_t identityPerm = 0x07'06'05'04'03'02'01'00;
	uint64_t permBytes = _pext_u64(identityPerm, extMask);

	// Convert bytes to pack
	__m256i perm = BytesToPack(permBytes);
	return perm;
}

static inline std::array<Trinary, 4> CompressBytes(std::array<Trinary, 4> x, uint32_t mask)
{
	// Expand each bit in mask to fill a byte
	uint32_t extMask = _pdep_u32(mask, 0x01010101) * 255;

	// Cast and compress
	uint32_t punn = std::bit_cast<uint32_t>(x);
	uint32_t res = _pext_u32(punn, extMask);

	return std::bit_cast<std::array<Trinary, 4>>(res);
}

void IntervalExtract(__m256d* newInfs, __m256d* newSups, std::array<Trinary, 4>* newDef,
	__m256d infs, __m256d sups, std::array<Trinary, 4> def, uint32_t mask)
{
	// Compress packs
	__m256i perm = GetCompressPerm(mask);
	__m256d compressedInfs = FLT_TO_DBL(_mm256_permutevar8x32_ps(DBL_TO_FLT(infs), perm));
	__m256d compressedSups = FLT_TO_DBL(_mm256_permutevar8x32_ps(DBL_TO_FLT(sups), perm));

	// Compress def
	auto compressedDef = CompressBytes(def, mask);

	// Return
	*newInfs = compressedInfs;
	*newSups = compressedSups;
	*newDef = compressedDef;
}

PackPair IntervalAbove(__m256d infs, __m256d sups, double x)
{
	__m256d xPack = _mm256_set1_pd(x);
	__m256d infGreater = _mm256_cmp_pd(infs, xPack, GREATER);
	__m256d supGreater = _mm256_cmp_pd(sups, xPack, GREATER);
	return { infGreater, supGreater };
}

__m256d IntervalContains(__m256d infs, __m256d sups, double x)
{
	__m256d xPack = _mm256_set1_pd(x);
	__m256d infBelow = _mm256_cmp_pd(infs, xPack, LESS_EQUAL);
	__m256d supAbove = _mm256_cmp_pd(sups, xPack, GREATER_EQUAL);
	return _mm256_and_pd(infBelow, supAbove);
}

__m256d IntervalEquals(__m256d infs, __m256d sups, double x)
{
	__m256d xPack = _mm256_set1_pd(x);
	__m256d infEqual = _mm256_cmp_pd(infs, xPack, EQUAL);
	__m256d supEqual = _mm256_cmp_pd(sups, xPack, EQUAL);
	return _mm256_and_pd(infEqual, supEqual);
}

Interval log2(const Interval& b, const Interval& x)
{
	HANDLE_EMPTY2(b, x);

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
		IntervalExtract(&noSplitBInfLog, &noSplitBSupLog, &noSplitBDef, bInfLog, bSupLog, bDef, noSplitBitMask);

		// Compute bounds of non-splitting intervals
		Pairwise4<LogBoundsSimd>(newInfs, newSups, noSplitBInfLog, noSplitBSupLog, xInfLog, xSupLog, noSplitNum, x.intNum);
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
		IntervalExtract(&splitBInfLog, &splitBSupLog, &splitBDef, bInfLog, bSupLog, bDef, splitBitMask);

		// Compute splitting endpoints
		std::tie(splitInf, splitSup) = PairwiseMinMax<SplitBoundsSimd>(bInfLog, bSupLog, xInfLog, xSupLog, splitNum, x.intNum);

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

	return Reduce(newInfs, newSups, newDef.data(), newAllDef, newAllCont, newNum);
}

} // End namespace hotia