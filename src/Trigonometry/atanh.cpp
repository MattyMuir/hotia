#include "atanh.h"

#include <limits>

#define SLEEF_STATIC_LIBS
#include <sleef.h>

#include "../Utility/macros.h"
#include "../Interleave/interleave.h"
#include "../Utility/domain.h"
#include "../Utility/nudge.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

struct AtanhSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_atanhd4_u10avx2(x);
	}
};

Interval atanh(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Determine properties
	auto [defInfs, defSups] = IntervalOverlaps(x.infs, x.sups, -1.0, 1.0);
	auto newDef = PackToTrinaries(defInfs, defSups);
	newDef = Trinary::AndArray(newDef, x.def);

	bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);

	// Compute atanh
	__m256d newInfs, newSups;
	UnaryInterleave<AtanhSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

	// Nudging
	newInfs = Prev(newInfs);
	newSups = Next(newSups);

	// Blend in -infinity and infinity
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d negInfinity = _mm256_set1_pd(-Infinity);
	__m256d posInfinity = _mm256_set1_pd(Infinity);
	__m256d infOverNegOne = _mm256_cmp_pd(x.infs, _mm256_set1_pd(-1.0), GREATER);
	__m256d supSubOne = _mm256_cmp_pd(x.sups, _mm256_set1_pd(1.0), LESS);
	newInfs = _mm256_blendv_pd(negInfinity, newInfs, infOverNegOne);
	newSups = _mm256_blendv_pd(posInfinity, newSups, supSubOne);

	return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
}

} // End namespace hotia