#include "atan2.h"

#include "../Utility/macros.h"
#include "../Utility/compress.h"
#include "../Utility/domain.h"
#include "../Utility/constants.h"
#include "../Pairwise/pairwiseminmax.h"
#include "../Pairwise/pairwise42.h"
#include "../Sleef/hotiasleef.h"
#include "../Reduction/reduction.h"

namespace hotia
{

struct Atan2NoSplitSimd
{
	PackPair operator()(__m256d xInfs, __m256d xSups, __m256d yInfs, __m256d ySups) const
	{
		// Boolean table
		__m256d zero = _mm256_setzero_pd();
		__m256d ysle = _mm256_cmp_pd(ySups, zero, LESS_EQUAL);
		__m256d xslt = _mm256_cmp_pd(xSups, zero, LESS);
		__m256d yilt = _mm256_cmp_pd(yInfs, zero, LESS);
		__m256d xigt = _mm256_cmp_pd(xInfs, zero, GREATER);

		// Inf x argument
		__m256d infArgXIsS = _mm256_or_pd(ysle, _mm256_and_pd(xslt, yilt));
		__m256d infArgX = _mm256_blendv_pd(xInfs, xSups, infArgXIsS);

		// Inf y argument
		__m256d infArgY = _mm256_blendv_pd(yInfs, ySups, xigt);

		// Sup x argument
		__m256d supArgXIsI = _mm256_or_pd(ysle, _mm256_and_pd(xigt, yilt));
		__m256d supArgX = _mm256_blendv_pd(xSups, xInfs, supArgXIsI);

		// Sup y argument
		__m256d supArgY = _mm256_blendv_pd(yInfs, ySups, xslt);

		return { Sleef_atan2d4_u35avx2(infArgX, infArgY), Sleef_atan2d4_u35avx2(supArgX, supArgY) };
	}
};

struct Atan2SplitSimd
{
	PackPair operator()(__m256d xInfs, __m256d xSups, __m256d, __m256d ySups) const
	{
		__m256d is = Sleef_atan2d4_u35avx2(xInfs, ySups);
		__m256d ss = Sleef_atan2d4_u35avx2(xSups, ySups);

		// Determine mins
		__m256d zero = _mm256_setzero_pd();
		__m256d mins = _mm256_set1_pd(PI_DOWN);
		mins = _mm256_blendv_pd(mins, _mm256_and_pd(ss, _mm256_cmp_pd(ySups, zero, LESS_EQUAL)), _mm256_cmp_pd(xSups, zero, GREATER));

		// Determine maxs
		__m256d maxs = is;
		maxs = _mm256_blendv_pd(maxs, _mm256_set1_pd(-PI_HALF_DOWN), _mm256_cmp_pd(ySups, zero, EQUAL));
		maxs = _mm256_and_pd(maxs, _mm256_cmp_pd(ySups, zero, LESS_EQUAL));

		return { mins, maxs };
	}
};

/// We handle 4 cases separately
/// 1. When x spans zero (xi < 0 && xs >= 0) and y contains negatives (yi < 0)
///		The result splits, always with a min of -pi and a max of pi, so we use a minmax on all these cases
/// 2. When x = [0, 0]
///		This produces [pi, pi] when y is negative, and [0, 0] when y is positive, or both
/// 3. When y = [0, 0]
///		This produces [-pi/2, -pi/2] when x is negative, and [pi/2, pi/2] when x is positive, or both
/// 4. All remaining intervals do not split, and their extrema are found at the corners
Interval atan2v2(const Interval& x, const Interval& y)
{
	HANDLE_EMPTY2(x, y);

	__m256d zero = _mm256_setzero_pd();
	__m256d xMaySplit = _mm256_and_pd(_mm256_cmp_pd(x.infs, zero, LESS), _mm256_cmp_pd(x.sups, zero, GREATER_EQUAL));
	__m256d yMaySplit = _mm256_cmp_pd(y.infs, zero, LESS);
	__m256d xIsZero = IntervalEquals(x.infs, x.sups, 0);
	__m256d yIsZero = IntervalEquals(y.infs, y.sups, 0);

	Interval xSplit = CompressInterval(x, xMaySplit);
	Interval xNoSplit = CompressInterval(x, _mm256_and_pd(NOT(xMaySplit), NOT(xIsZero)));
	Interval ySplit = CompressInterval(y, yMaySplit);
	Interval yNoSplit = CompressInterval(y, _mm256_and_pd(NOT(yMaySplit), NOT(yIsZero)));

	// Return values
	size_t writeIdx = 0;
	std::array<double, 16> newInfs, newSups;

	// Case 1
	double splitSup, splitInf;
	bool hasSplit = xSplit.intNum && ySplit.intNum;
	if (hasSplit)
		std::tie(splitSup, splitInf) = PairwiseMinMax<Atan2SplitSimd>(xSplit.infs, xSplit.sups, ySplit.infs, ySplit.sups, xSplit.intNum, ySplit.intNum);

	if (hasSplit)
	{
		newInfs[writeIdx] = -PI_UP;
		newSups[writeIdx] = splitSup;
		writeIdx++;
		newInfs[writeIdx] = splitInf;
		newSups[writeIdx] = PI_UP;
		writeIdx++;
	}

	// Case 4
	Pairwise42<Atan2NoSplitSimd>((__m256d*)(newInfs.data() + writeIdx), (__m256d*)(newSups.data() + writeIdx), xNoSplit.infs, xNoSplit.sups, yNoSplit.infs, yNoSplit.sups, xNoSplit.intNum, yNoSplit.intNum);
	writeIdx += xNoSplit.intNum * yNoSplit.intNum;
	Pairwise42<Atan2NoSplitSimd>((__m256d*)(newInfs.data() + writeIdx), (__m256d*)(newSups.data() + writeIdx), xSplit.infs, xSplit.sups, yNoSplit.infs, yNoSplit.sups, xSplit.intNum, yNoSplit.intNum);
	writeIdx += xSplit.intNum * yNoSplit.intNum;
	Pairwise42<Atan2NoSplitSimd>((__m256d*)(newInfs.data() + writeIdx), (__m256d*)(newSups.data() + writeIdx), xNoSplit.infs, xNoSplit.sups, ySplit.infs, ySplit.sups, xNoSplit.intNum, ySplit.intNum);
	writeIdx += xNoSplit.intNum * ySplit.intNum;

	// Case 2
	if (SIZED_ANY(xIsZero, x.intNum))
	{
		if (SIZED_ANY(_mm256_cmp_pd(y.infs, zero, LESS), y.intNum))
		{
			newInfs[writeIdx] = PI_DOWN;
			newSups[writeIdx] = PI_UP;
			writeIdx++;
		}
		if (SIZED_ANY(_mm256_cmp_pd(y.sups, zero, GREATER), y.intNum))
		{
			newInfs[writeIdx] = 0;
			newSups[writeIdx] = 0;
			writeIdx++;
		}
	}

	// Case 3
	if (SIZED_ANY(yIsZero, y.intNum))
	{
		if (SIZED_ANY(_mm256_cmp_pd(x.infs, zero, LESS), x.intNum))
		{
			newInfs[writeIdx] = -PI_HALF_UP;
			newSups[writeIdx] = -PI_HALF_DOWN;
			writeIdx++;
		}
		if (SIZED_ANY(_mm256_cmp_pd(x.sups, zero, GREATER), x.intNum))
		{
			newInfs[writeIdx] = PI_HALF_DOWN;
			newSups[writeIdx] = PI_HALF_UP;
			writeIdx++;
		}
	}

	// Load into packs
	__m256d newInfsP[4], newSupsP[4];
	for (size_t i = 0; i < 4; i++)
	{
		newInfsP[i] = _mm256_loadu_pd(newInfs.data() + i * 4);
		newSupsP[i] = _mm256_loadu_pd(newSups.data() + i * 4);
	}

	std::array<Trinary, 16> def;
	std::fill(def.begin(), def.end(), T);
	return Reduce(newInfsP, newSupsP, def, true, true, writeIdx);
}

} // End namespace hotia