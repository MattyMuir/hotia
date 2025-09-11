#include "atanh.h"

#include <limits>

#include "../Sleef/hotiasleef.h"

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
		static constexpr double LinearThreshold = 2.1491193328908206e-08;
		__m256d y = Sleef_atanhd4_u10avx2(x);
		__m256d isLinear = _mm256_cmp_pd(Abs(x), _mm256_set1_pd(LinearThreshold), LESS_EQUAL);
		return _mm256_blendv_pd(y, x, isLinear);
	}
};

Interval atanh(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(atanh, x);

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