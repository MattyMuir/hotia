#include "gamma.h"

#include <limits>

#include "../Sleef/hotiasleef.h"

#include "../Utility/macros.h"
#include "../Utility/extract.h"
#include "../Utility/nudge.h"
#include "../Reduction/reduce4.h"
#include "../Reduction/reduction.h"
#include "../Interleave/interleave.h"
#include "../Utility/domain.h"

#include "gammaturning.h"

namespace hotia
{

struct GammaSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_tgammad4_u10avx2(x);
	}
};

static inline __m256d ClampSegments(__m256d seg)
{
	seg = _mm256_max_pd(seg, _mm256_setzero_pd());
	return seg;
}

template <size_t Offset>
void LoadTurning(__m256d& turnX, __m256d& turnY, __m256d infSegments, size_t num)
{
	// Convert segments to integers
	__m128i segments = _mm256_cvtpd_epi32(infSegments);
	uint32_t segmentsMem[4];
	_mm_storeu_si128((__m128i*)segmentsMem, segments);

	// Load from LUT
	double turnXMem[4];
	double turnYMem[4];
	for (size_t i = 0; i < num; i++)
	{
		uint32_t seg = segmentsMem[i];
		turnXMem[i] = GammaTurnXLow[seg - Offset];
		turnYMem[i] = GammaTurnY[seg - Offset];
	}

	// Return
	turnX = _mm256_loadu_pd(turnXMem);
	turnY = _mm256_loadu_pd(turnYMem);
}

__m256d IsPole(__m256d x)
{
	__m256d rounded = _mm256_ceil_pd(x);

	// I subtract and compare with zero to give false for Infinity
	__m256d del = _mm256_sub_pd(x, rounded);
	__m256d isInteger = _mm256_cmp_pd(del, _mm256_setzero_pd(), EQUAL);

	__m256d isNegative = _mm256_cmp_pd(x, _mm256_setzero_pd(), LESS_EQUAL);
	return _mm256_and_pd(isInteger, isNegative);
}

__m256d SegmentParity(__m256d seg)
{
	// Convert segments to integers
	__m128i segInt = _mm256_cvtpd_epi32(seg);

	// Move LSB (parity bit) to MSB
	__m128i isOdd = _mm_slli_epi32(segInt, 31);

	// Sign extend to 64 bit and cast to double
	return INT_TO_DBL(_mm256_cvtepi32_epi64(isOdd));
}

__m256d InsertPoles(__m256d isPole, __m256d y, __m256d parity)
{
	// Choose infinities based on endpoint parity
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d posInfinity = _mm256_set1_pd(Infinity);
	__m256d negInfinity = _mm256_set1_pd(-Infinity);
	__m256d poleValues = _mm256_blendv_pd(posInfinity, negInfinity, parity);

	// Blend in pole values for poles
	return _mm256_blendv_pd(y, poleValues, isPole);
}

__m256d ContainsPoint(__m256d infs, __m256d sups, __m256d turnX)
{
	__m256d infBelow = _mm256_cmp_pd(infs, turnX, LESS_EQUAL);
	__m256d supAbove = _mm256_cmp_pd(sups, turnX, GREATER);
	return _mm256_and_pd(infBelow, supAbove);
}

template <bool IsPos>
__m256d KeepIf(__m256d a, __m256d replace)
{
	static constexpr int CompOp = IsPos ? GREATER_EQUAL : LESS_EQUAL;
	__m256d criteria = _mm256_cmp_pd(a, _mm256_setzero_pd(), CompOp);
	return _mm256_blendv_pd(replace, a, criteria);
}

template <bool IsPos, bool OutOfRangeCheck = false>
__m256d KeepValidTurning(__m256d turnX, __m256d turnY, __m256d infs, __m256d sups, __m256d replace)
{
	__m256d hasTurn = ContainsPoint(infs, sups, turnX);
	if constexpr (OutOfRangeCheck)
	{
		static constexpr double rangeEnd = 1 - ((double)GammaLargestSegment);
		__m256d rangeEndPack = _mm256_set1_pd(rangeEnd);
		__m256d outOfRange = _mm256_cmp_pd(infs, rangeEndPack, LESS);
		hasTurn = _mm256_or_pd(hasTurn, outOfRange);
	}
	static constexpr int CompOp = IsPos ? GREATER_EQUAL : LESS_EQUAL;
	__m256d correctSign = _mm256_cmp_pd(turnY, _mm256_setzero_pd(), CompOp);
	__m256d keep = _mm256_and_pd(hasTurn, correctSign);
	return _mm256_blendv_pd(replace, turnY, keep);
}

__m256d Min6(__m256d x0, __m256d x1, __m256d x2, __m256d x3, __m256d x4, __m256d x5)
{
	__m256d mins = _mm256_min_pd(x0, x1);
	mins = _mm256_min_pd(mins, x2);
	mins = _mm256_min_pd(mins, x3);
	mins = _mm256_min_pd(mins, x4);
	mins = _mm256_min_pd(mins, x5);
	return mins;
}

__m256d Max5(__m256d x0, __m256d x1, __m256d x2, __m256d x3, __m256d x4)
{
	__m256d maxs = _mm256_max_pd(x0, x1);
	maxs = _mm256_max_pd(maxs, x2);
	maxs = _mm256_max_pd(maxs, x3);
	maxs = _mm256_max_pd(maxs, x4);
	return maxs;
}

__m256d ClampBelowLargest(__m256d p)
{
	__m256d largestSeg = _mm256_set1_pd((double)GammaLargestSegment);
	__m256d clamped = _mm256_min_pd(p, largestSeg);
	return clamped;
}

__m256d ClampAboveTwo(__m256d p)
{
	__m256d two = _mm256_set1_pd(2.0);
	__m256d clamped = _mm256_max_pd(p, two);
	return clamped;
}

Interval gamma(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(gamma, x);

	// Calculate gamma of endpoints
	__m256d infGamma, supGamma;
	UnaryInterleave<GammaSimd>(&infGamma, &supGamma, x.infs, x.sups, x.intNum);

	// Calculate segments
	__m256d one = _mm256_set1_pd(1.0);
	__m256d infSegments = _mm256_sub_pd(one, _mm256_ceil_pd(Next(x.infs)));
	__m256d supSegments = _mm256_sub_pd(one, _mm256_ceil_pd(x.sups));

	// Clamp segments into range [0, Infinity]
	infSegments = ClampSegments(infSegments);
	supSegments = ClampSegments(supSegments);

	// Update gammas with poles
	__m256d infParity = SegmentParity(infSegments);
	__m256d supParity = SegmentParity(supSegments);
	__m256d infPole = IsPole(x.infs);
	__m256d supPole = IsPole(x.sups);
	infGamma = InsertPoles(infPole, infGamma, infParity);
	supGamma = InsertPoles(supPole, supGamma, supParity);

	// Find splitting intervals
	__m256d splitting = _mm256_cmp_pd(infSegments, supSegments, NOT_EQUAL);
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d infNegInfinity = _mm256_cmp_pd(infSegments, _mm256_set1_pd(Infinity), EQUAL);
	splitting = _mm256_or_pd(splitting, infNegInfinity);

	// Clamp segments below largest
	infSegments = ClampBelowLargest(infSegments);

	// Determine properties
	__m256d defInfs = NOT(_mm256_or_pd(_mm256_or_pd(infPole, supPole), splitting));
	__m256d defSups = NOT(_mm256_and_pd(infPole, _mm256_cmp_pd(x.infs, x.sups, EQUAL)));
	auto intervalDef = PackToTrinaries(defInfs, defSups);
	intervalDef = Trinary::AndArray(intervalDef, x.def);
	bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);
	bool newAllCont = x.allCont && SIZED_NONE(splitting, x.intNum);

	// === Compute Non Splitting Intervals ===
	__m256d noSplitInfs = _mm256_setzero_pd(), noSplitSups = _mm256_setzero_pd();
	if (!SIZED_ALL(splitting, x.intNum))
	{
		// Compute initial newInfs and newSups
		noSplitInfs = _mm256_min_pd(infGamma, supGamma);
		noSplitSups = _mm256_max_pd(infGamma, supGamma);

		// Nudging
		noSplitInfs = Prev(noSplitInfs);
		noSplitSups = Next(noSplitSups);

		// Load turning points from LUT
		__m256d turnX, turnY;
		LoadTurning<0>(turnX, turnY, infSegments, x.intNum);

		// Blend in turning points
		__m256d hasTurning = ContainsPoint(x.infs, x.sups, turnX);
		__m256d rangeEnd = _mm256_set1_pd((double)GammaLargestSegment);
		__m256d outOfRange = _mm256_cmp_pd(infSegments, rangeEnd, EQUAL);
		hasTurning = _mm256_or_pd(hasTurning, outOfRange);

		__m256d hasNegTurning = _mm256_and_pd(infParity, hasTurning);
		__m256d hasPosTurning = _mm256_andnot_pd(infParity, hasTurning);

		noSplitInfs = _mm256_blendv_pd(noSplitInfs, turnY, hasPosTurning);
		noSplitSups = _mm256_blendv_pd(noSplitSups, turnY, hasNegTurning);
	}

	// === Compute Splitting Intervals ===
	__m256d splitNegSups = _mm256_setzero_pd(), splitPosInfs = _mm256_setzero_pd();
	if (SIZED_ANY(splitting, x.intNum))
	{
		// Clamp segments over two before loading from memory
		infSegments = ClampAboveTwo(infSegments);

		// Load all turning points
		__m256d turnX, turnY;
		__m256d turnXm1, turnYm1;
		__m256d turnXm2, turnYm2;
		LoadTurning<0>(turnX, turnY, infSegments, x.intNum);
		LoadTurning<1>(turnXm1, turnYm1, infSegments, x.intNum);
		LoadTurning<2>(turnXm2, turnYm2, infSegments, x.intNum);

		// === Highest negative value ===
		// Constants
		static constexpr double Infinity = std::numeric_limits<double>::infinity();
		__m256d negInfinity = _mm256_set1_pd(-Infinity);

		// Candidate values
		__m256d candidate1 = Next(KeepIf<false>(infGamma, negInfinity));
		__m256d candidate2 = Next(KeepIf<false>(supGamma, negInfinity));
		__m256d candidate3 = KeepValidTurning<false, true>(turnX, turnY, x.infs, x.sups, negInfinity);
		__m256d candidate4 = KeepValidTurning<false>(turnXm1, turnYm1, x.infs, x.sups, negInfinity);
		__m256d candidate5 = KeepValidTurning<false>(turnXm2, turnYm2, x.infs, x.sups, negInfinity);
		splitNegSups = Max5(candidate1, candidate2, candidate3, candidate4, candidate5);

		// === Lowest positive value ===
		// Constants
		__m256d posInfinity = _mm256_set1_pd(Infinity);

		// Candidate values
		candidate1 = Prev(KeepIf<true>(infGamma, posInfinity));
		candidate2 = Prev(KeepIf<true>(supGamma, posInfinity));
		candidate3 = KeepValidTurning<true, true>(turnX, turnY, x.infs, x.sups, posInfinity);
		candidate4 = KeepValidTurning<true>(turnXm1, turnYm1, x.infs, x.sups, posInfinity);
		candidate5 = KeepValidTurning<true>(turnXm2, turnYm2, x.infs, x.sups, posInfinity);

		__m256d posTurnX = _mm256_set1_pd(GammaPosMinXLow);
		__m256d posTurnY = _mm256_set1_pd(GammaPosMinY);
		__m256d candidate6 = KeepValidTurning<true>(posTurnX, posTurnY, x.infs, x.sups, posInfinity);
		splitPosInfs = Min6(candidate1, candidate2, candidate3, candidate4, candidate5, candidate6);
	}

	// Prepare return arrays
	double newInfsMem[8], newSupsMem[8];

	// Blend non split intervals with first half of split intervals
	__m256d negInfinity = _mm256_set1_pd(-Infinity);
	__m256d firstNewInfs = _mm256_blendv_pd(noSplitInfs, negInfinity, splitting);
	__m256d firstNewSups = _mm256_blendv_pd(noSplitSups, splitNegSups, splitting);
	_mm256_storeu_pd(newInfsMem, firstNewInfs);
	_mm256_storeu_pd(newSupsMem, firstNewSups);

	// Copy properties
	std::array<Trinary, 16> newDef;
	memcpy(newDef.data(), intervalDef.data(), 4);

	// Add remaining splitting intervals
	uint32_t splitMask = _mm256_movemask_pd(splitting);
	size_t writeIdx = x.intNum;
	for (size_t i = 0; i < x.intNum; i++)
	{
		if (splitMask & 1)
		{
			newInfsMem[writeIdx] = EXTRACT(splitPosInfs, i);
			newSupsMem[writeIdx] = Infinity;
			newDef[writeIdx] = intervalDef[i];
			writeIdx++;
		}
		splitMask >>= 1;
	}

	// Load into packs and return
	__m256d newInfs[2], newSups[2];
	for (size_t i = 0; i < 2; i++)
	{
		newInfs[i] = _mm256_loadu_pd(newInfsMem + i * 4);
		newSups[i] = _mm256_loadu_pd(newSupsMem + i * 4);
	}
	return Reduce(newInfs, newSups, newDef, newAllDef, newAllCont, writeIdx);
}

} // End namespace hotia