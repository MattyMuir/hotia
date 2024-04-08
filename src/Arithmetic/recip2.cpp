#include "recip2.h"

#include <limits>

#include "../Utility/macros.h"
#include "../Utility/domain.h"
#include "../Utility/compress.h"
#include "../Utility/horizontal.h"

namespace hotia
{

static inline __m256d IsSplitting(__m256d infs, __m256d sups)
{
	__m256d zero = _mm256_setzero_pd();
	__m256d infNonzero = _mm256_cmp_pd(infs, zero, NOT_EQUAL);
	__m256d supNonzero = _mm256_cmp_pd(sups, zero, NOT_EQUAL);

	__m256d signDif = _mm256_xor_pd(infs, sups);

	return _mm256_and_pd(signDif, _mm256_and_pd(infNonzero, supNonzero));
}

Interval Reciprocal2(const Interval& x)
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

	// Compute non-splitting values
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d one = _mm256_set1_pd(1.0);
	__m256d recipInfs = _mm256_div_pd(one, x.infs);
	__m256d recipSups = _mm256_div_pd(one, x.sups);

	// Compress
	__m256d noSplitInfs, noSplitSups;
	std::array<Trinary, 4> noSplitDef;
	CompressInterval(&noSplitInfs, &noSplitSups, &noSplitDef, recipSups, recipInfs, x.def, ~_mm256_movemask_pd(splitting));

	// Compute splitting values
	__m256d splitNegSups = _mm256_blendv_pd(_mm256_set1_pd(-Infinity), recipInfs, splitting);
	__m256d splitPosInfs = _mm256_blendv_pd(_mm256_set1_pd(Infinity), recipSups, splitting);

	double splitNegSup = HMax(splitNegSups);
	double splitPosInf = HMin(splitPosInfs);

	bool b = true;
}

} // End namespace hotia