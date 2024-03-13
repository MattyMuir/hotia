#include "asin.h"

#define SLEEF_STATIC_LIBS
#include <sleef.h>

#include "../Utility/macros.h"
#include "../Utility/nudge.h"
#include "../Utility/convert.h"
#include "../Utility/constants.h"
#include "../Unary/interleave.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

struct AsinSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_asind4_u35avx2(x);
	}
};

Interval asin(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Compute asins
	__m256d newInfs, newSups;
	UnaryInterleave<AsinSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

	// Nudging
	static constexpr uint64_t nudgeFactor = std::bit_cast<uint64_t>(3.885780586188048e-16);
	newInfs = MulPrev<nudgeFactor>(newInfs);
	newSups = MulNext<nudgeFactor>(newSups);

	// Determine properties
	__m256d negOne = _mm256_set1_pd(-1.0);
	__m256d posOne = _mm256_set1_pd(1.0);

	__m256d infOverNegOne = _mm256_cmp_pd(x.infs, negOne, GREATER_EQUAL);
	__m256d infSubOne = _mm256_cmp_pd(x.infs, posOne, LESS_EQUAL);
	__m256d supOverNegOne = _mm256_cmp_pd(x.sups, negOne, GREATER_EQUAL);
	__m256d supSubOne = _mm256_cmp_pd(x.sups, posOne, LESS_EQUAL);

	__m256d defSups = _mm256_and_pd(infSubOne, supOverNegOne);
	__m256d defInfs = _mm256_and_pd(infOverNegOne, supSubOne);

	std::array<Trinary, 4> def = PackToTrinaries(defInfs, defSups);

	// Blend in -pi/2 and pi/2
	__m256d negPiHalf = _mm256_set1_pd(-PI_HALF_UP);
	__m256d posPiHalf = _mm256_set1_pd(PI_HALF_UP);
	newInfs = _mm256_blendv_pd(negPiHalf, newInfs, infOverNegOne);
	newSups = _mm256_blendv_pd(posPiHalf, newSups, supSubOne);

	// Update allDef
	uint32_t containerMask = (1 << x.intNum) - 1;
	bool allDef = (~_mm256_movemask_pd(defInfs) & containerMask) ? false : x.allDef;

	return Reduce4(newInfs, newSups, def.data(), allDef, x.allCont, x.intNum);
}

} // End namespace hotia