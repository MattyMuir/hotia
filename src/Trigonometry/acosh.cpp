#include "acosh.h"

#define SLEEF_STATIC_LIBS
#include <sleef.h>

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

	// Compute acosh
	__m256d newInfs, newSups;
	UnaryInterleave<AcoshSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);
	newInfs = Prev(newInfs);
	newSups = Next(newSups);

	// Determine properties
	__m256d one = _mm256_set1_pd(1.0);
	__m256d infOverOne = _mm256_cmp_pd(x.infs, one, GREATER_EQUAL);
	__m256d supOverOne = _mm256_cmp_pd(x.sups, one, GREATER_EQUAL);
	std::array<Trinary, 4> def = PackToTrinaries(infOverOne, supOverOne);

	// Blend in zero
	__m256d zero = _mm256_setzero_pd();
	newInfs = _mm256_blendv_pd(zero, newInfs, infOverOne);

	// Update allDef
	uint32_t containerMask = (1 << x.intNum) - 1;
	bool allDef = (~_mm256_movemask_pd(infOverOne) & containerMask) ? false : x.allDef;

	return Reduce4(newInfs, newSups, def.data(), allDef, x.allCont, x.intNum);
}

} // End namespace hotia