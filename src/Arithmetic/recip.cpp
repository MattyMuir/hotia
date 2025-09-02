#include "recip.h"

#include <limits>

#include "../Utility/macros.h"
#include "../Utility/domain.h"
#include "../Utility/compress.h"
#include "../Utility/horizontal.h"
#include "../Utility/extract.h"
#include "../Utility/nudge.h"

namespace hotia
{

static inline __m256d ContainerMask(size_t num)
{
	uint32_t bitMask = ~(0xff'ff'ff'ffULL << (num * 8));
	__m128i maskExt = _mm_cvtsi32_si128(bitMask);
	return INT_TO_DBL(_mm256_cvtepi8_epi64(maskExt));
}

static inline __m256d IsSplitting(__m256d infs, __m256d sups)
{
	__m256d zero = _mm256_setzero_pd();
	__m256d infNonzero = _mm256_cmp_pd(infs, zero, NOT_EQUAL);
	__m256d supNonzero = _mm256_cmp_pd(sups, zero, NOT_EQUAL);

	__m256d signDif = _mm256_xor_pd(infs, sups);

	return _mm256_and_pd(signDif, _mm256_and_pd(infNonzero, supNonzero));
}

static inline __m256d InsertMask(size_t pos)
{
	uint32_t mask = 0x10'20'40'80 << pos;
	__m128i maskExt = _mm_cvtsi32_si128(mask);
	return INT_TO_DBL(_mm256_cvtepi8_epi64(maskExt));
}

void Insert(__m256d& p, double val, size_t pos)
{
	__m256d valPack = _mm256_set1_pd(val);
	p = _mm256_blendv_pd(p, valPack, InsertMask(pos));
}

void ThreeReduce(__m256d& infs, __m256d& sups, std::array<Trinary, 4>& def)
{
	def[1] = Trinary::AndOr(def[1], def[2]);

	EXTRACT(infs, 1) = std::min(EXTRACT(infs, 1), EXTRACT(infs, 2));
	EXTRACT(sups, 1) = std::max(EXTRACT(sups, 1), EXTRACT(sups, 2));
}

Interval Reciprocal(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Property tracking
	__m256d zero = _mm256_setzero_pd();
	__m256d defInfs = NOT(IntervalContains(x.infs, x.sups, 0.0));
	__m256d defSups = NOT(IntervalEquals(x.infs, x.sups, 0.0));
	auto newDef = PackToTrinaries(defInfs, defSups);
	newDef = Trinary::AndArray(newDef, x.def);

	bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);

	// Determine splitting intervals
	__m256d splitting = IsSplitting(x.infs, x.sups);
	__m256d containerMask = ContainerMask(x.intNum);
	splitting = _mm256_and_pd(splitting, containerMask);
	uint32_t splitMask = _mm256_movemask_pd(splitting) & _mm256_movemask_pd(defSups);
	uint32_t noSplitMask = ~splitMask & ((1 << x.intNum) - 1) & _mm256_movemask_pd(defSups);
	size_t splitNum = std::popcount(splitMask);
	size_t noSplitNum = std::popcount(noSplitMask);

	bool newAllCont = x.allCont && SIZED_NONE(splitting, x.intNum);

	// Compute reciprocals
	// Divisions by denormals can cause MS switches which are incredibly slow
	// Blend in dummy values into unused slots to prevent denormals in uninitialized slots
	__m256d one = _mm256_set1_pd(1.0);
	__m256d recipInfs = _mm256_div_pd(one, _mm256_blendv_pd(one, x.infs, containerMask));
	__m256d recipSups = _mm256_div_pd(one, _mm256_blendv_pd(one, x.sups, containerMask));

	// Update signs of reciprocals
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	recipInfs = _mm256_blendv_pd(_mm256_set1_pd(Infinity), recipInfs, _mm256_cmp_pd(x.infs, zero, NOT_EQUAL));
	recipSups = _mm256_blendv_pd(_mm256_set1_pd(-Infinity), recipSups, _mm256_cmp_pd(x.sups, zero, NOT_EQUAL));

	// === Non Splitting ===
	__m256d noSplitInfs, noSplitSups;
	std::array<Trinary, 4> noSplitDef;
	CompressInterval(&noSplitInfs, &noSplitSups, &noSplitDef, recipSups, recipInfs, newDef, noSplitMask); // NOLINT

	if (noSplitNum == 3 && splitNum)
	{
		ThreeReduce(noSplitInfs, noSplitSups, noSplitDef);
		noSplitNum = 2;
	}

	// === Splitting ===
	// Replace inactive cells with infinity before horizontal reduction
	__m256d splitNegSups = _mm256_blendv_pd(_mm256_set1_pd(-Infinity), recipInfs, splitting);
	__m256d splitPosInfs = _mm256_blendv_pd(_mm256_set1_pd(Infinity), recipSups, splitting);

	// Horizontally reduce with min/max
	double splitNegSup = HMax(splitNegSups);
	double splitPosInf = HMin(splitPosInfs);

	// Insert splitting intervals into results
	size_t newNum = noSplitNum;
	if (splitNum)
	{
		Insert(noSplitInfs, -Infinity, noSplitNum);
		Insert(noSplitSups, splitNegSup, noSplitNum);

		Insert(noSplitInfs, splitPosInf, noSplitNum + 1);
		Insert(noSplitSups, Infinity, noSplitNum + 1);

		noSplitDef[noSplitNum] = TF;
		noSplitDef[noSplitNum + 1] = TF;

		newNum += 2;
	}

	// Nudging
	noSplitInfs = Prev(noSplitInfs);
	noSplitSups = Next(noSplitSups);

	return Interval{ noSplitInfs, noSplitSups, newNum, noSplitDef, newAllDef, newAllCont };
}

} // End namespace hotia