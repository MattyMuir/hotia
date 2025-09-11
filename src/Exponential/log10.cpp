#include "log10.h"

#include "../Sleef/hotiasleef.h"

#include "../Utility/macros.h"
#include "../Utility/nudge.h"
#include "../Utility/domain.h"
#include "../Interleave/interleave.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

struct Log10Simd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_log10d4_u10avx2(x);
	}
};

Interval log10(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(log10, x);

	// Determine properties
	auto [defInfs, defSups] = IntervalAbove(x.infs, x.sups, 0.0);
	auto newDef = PackToTrinaries(defInfs, defSups);
	newDef = Trinary::AndArray(newDef, x.def);

	bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);

	// Compute logs
	__m256d newInfs, newSups;
	UnaryInterleave<Log10Simd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

	// Nudging
	newInfs = Prev(newInfs);
	newSups = Next(newSups);

	// Blend in x = 0
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d x0Val = _mm256_set1_pd(-Infinity);
	newInfs = _mm256_blendv_pd(x0Val, newInfs, defInfs);

	return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
}

} // End namespace hotia