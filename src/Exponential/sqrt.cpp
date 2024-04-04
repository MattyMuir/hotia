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
		return _mm256_sqrt_pd(x);
	}
};

Interval sqrt(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Compute square roots
	__m256d newInfs, newSups;
	UnaryInterleave<SqrtSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);
	newInfs = Prev(newInfs);
	newSups = Next(newSups);

	// Determine properties
	__m256d zero = _mm256_setzero_pd();
	__m256d infPos = _mm256_cmp_pd(x.infs, zero, GREATER_EQUAL);
	__m256d supPos = _mm256_cmp_pd(x.sups, zero, GREATER_EQUAL);
	std::array<Trinary, 4> def = PackToTrinaries(infPos, supPos);

	// Blend in zero
	newInfs = _mm256_blendv_pd(zero, newInfs, infPos);

	// Update allDef
	uint32_t containerMask = (1 << x.intNum) - 1;
	bool allDef = (~_mm256_movemask_pd(infPos) & containerMask) ? false : x.allDef;

	return Reduce4(newInfs, newSups, def.data(), allDef, x.allCont, x.intNum);
}

} // End namespace hotia