#include "acos.h"

#define SLEEF_STATIC_LIBS
#include <sleef.h>

#include "../Utility/macros.h"
#include "../Utility/nudge.h"
#include "../Utility/domain.h"
#include "../Utility/constants.h"
#include "../Interleave/interleave.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

struct AcosSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_acosd4_u35avx2(x);
	}
};

Interval acos(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Compute asins
	__m256d newInfs, newSups;
	UnaryInterleave<AcosSimd>(&newSups, &newInfs, x.infs, x.sups, x.intNum);

	// Nudging
	static constexpr uint64_t nudgeFactor = std::bit_cast<uint64_t>(3.885780586188048e-16);
	newInfs = MulPrev<nudgeFactor>(newInfs);
	newSups = MulNext<nudgeFactor>(newSups);

	// Determine properties
	static constexpr uint64_t negOne = std::bit_cast<uint64_t>(-1.0);
	static constexpr uint64_t posOne = std::bit_cast<uint64_t>(1.0);
	__m256d infOverNegOne, supSubOne;
	std::array<Trinary, 4> def = WithinDomain<negOne, posOne>(x.infs, x.sups, &infOverNegOne, &supSubOne);

	// Blend in 0 and pi
	__m256d zero = _mm256_setzero_pd();
	__m256d pi = _mm256_set1_pd(PI_UP);
	newInfs = _mm256_blendv_pd(zero, newInfs, supSubOne);
	newSups = _mm256_blendv_pd(pi, newSups, infOverNegOne);

	// Update allDef
	uint32_t containerMask = (1 << x.intNum) - 1;
	bool allDef = (~_mm256_movemask_pd(_mm256_and_pd(infOverNegOne, supSubOne)) & containerMask) ? false : x.allDef;

	return Reduce4(newInfs, newSups, def.data(), allDef, x.allCont, x.intNum);
}

} // End namespace hotia