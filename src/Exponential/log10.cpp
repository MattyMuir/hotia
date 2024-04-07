#include "log10.h"

#define SLEEF_STATIC_LIBS
#include <sleef.h>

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

	// Determine properties
	__m256d zero = _mm256_setzero_pd();
	__m256d defInfs = _mm256_cmp_pd(x.infs, zero, GREATER);
	__m256d defSups = _mm256_cmp_pd(x.sups, zero, GREATER);
	std::array<Trinary, 4> newDef = PackToTrinaries(defInfs, defSups);

	// Clamp above 0
	__m256d clampedInfs = _mm256_max_pd(x.infs, zero);
	__m256d clampedSups = _mm256_max_pd(x.sups, zero);

	// Compute logs
	__m256d newInfs, newSups;
	UnaryInterleave<Log10Simd>(&newInfs, &newSups, clampedInfs, clampedSups, x.intNum);

	// Nudging
	newInfs = Prev(newInfs);
	newSups = Next(newSups);

	bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);
	return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
}

} // End namespace hotia