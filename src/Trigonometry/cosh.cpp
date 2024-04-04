#include "cosh.h"

#define SLEEF_STATIC_LIBS
#include <sleef.h>

#include "../Utility/nudge.h"
#include "../Interleave/interleave.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

__m256d GetTwoSidedMask(__m256d infs, __m256d sups)
{
	return _mm256_xor_pd(infs, sups);
}

struct CoshSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_coshd4_u35avx2(x);
	}
};

Interval cosh(const Interval& x)
{
	HANDLE_EMPTY(x);

	__m256d infCosh, supCosh;
	UnaryInterleave<CoshSimd>(&infCosh, &supCosh, x.infs, x.sups, x.intNum);

	// Check if interval is two-sided
	__m256d twoSided = GetTwoSidedMask(x.infs, x.sups);

	// Calculate mins and maxes
	__m256d newInfs = _mm256_min_pd(infCosh, supCosh);
	__m256d newSups = _mm256_max_pd(infCosh, supCosh);

	// Nudging
	static constexpr uint64_t nudgeFactor = std::bit_cast<uint64_t>(3.885780586188048e-16);
	newInfs = MulPrev<nudgeFactor>(newInfs);
	newSups = MulNext<nudgeFactor>(newSups);

	// Blend in minima
	__m256d one = _mm256_set1_pd(1.0);
	newInfs = _mm256_blendv_pd(newInfs, one, twoSided);

	return Reduce4(newInfs, newSups, x.def.data(), x.allDef, x.allCont, x.intNum);
}

} // End namespace hotia