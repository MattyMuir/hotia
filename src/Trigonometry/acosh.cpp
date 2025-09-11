#include "acosh.h"

#include "../Sleef/hotiasleef.h"

#include "../Utility/macros.h"
#include "../Utility/domain.h"
#include "../Utility/nudge.h"
#include "../Interleave/interleave.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

struct AcoshSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_acoshd4_u10avx2(x);
	}
};

Interval acosh(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(acosh, x);

	// Determine properties
	auto [defInfs, defSups] = IntervalAboveOrEq(x.infs, x.sups, 1.0);
	auto newDef = PackToTrinaries(defInfs, defSups);
	newDef = Trinary::AndArray(newDef, x.def);

	bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);

	// Compute acosh
	__m256d newInfs, newSups;
	UnaryInterleave<AcoshSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

	// Nudging
	newInfs = Prev(newInfs);
	newSups = Next(newSups);

	// Blend in zero
	__m256d zero = _mm256_setzero_pd();
	newInfs = _mm256_blendv_pd(zero, newInfs, defInfs);

	return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
}

} // End namespace hotia