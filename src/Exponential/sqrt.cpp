#include "sqrt.h"

#include <array>
#include <bit>

#include "../Utility/extract.h"
#include "../Utility/macros.h"
#include "../Utility/nudge.h"
#include "../Utility/domain.h"
#include "../Interleave/interleave.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

struct SqrtSimd
{
	__m256d operator()(__m256d x) const
	{
		/*
		STORE(x);
		for (size_t i = 0; i < 4; i++)
			if (::abs(xMem[i]) < DBL_MIN)
				bool b = true;
				*/
		return _mm256_sqrt_pd(x);
	}
};

Interval sqrt(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(sqrt, x);

	// Determine properties
	auto [defInfs, defSups] = IntervalAboveOrEq(x.infs, x.sups, 0.0);
	auto newDef = PackToTrinaries(defInfs, defSups);
	newDef = Trinary::AndArray(newDef, x.def);

	bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);

	// Compute square roots
	__m256d newInfs, newSups;
	UnaryInterleave<SqrtSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

	// Nudging
	newInfs = Prev(newInfs);
	newSups = Next(newSups);

	// Blend in zero
	__m256d zero = _mm256_setzero_pd();
	newInfs = _mm256_blendv_pd(zero, newInfs, defInfs);

	return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
}

} // End namespace hotia