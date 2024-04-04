#include "atanh.h"

#include <limits>

#define SLEEF_STATIC_LIBS
#include <sleef.h>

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
		return Sleef_atanhd4_u10avx2(x);
	}
};

Interval atanh(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Compute atanh
	__m256d newInfs, newSups;
	UnaryInterleave<AtanhSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);
	newInfs = Prev(newInfs);
	newSups = Next(newSups);

	// Determine properties
	static constexpr uint64_t negOne = std::bit_cast<uint64_t>(-1.0);
	static constexpr uint64_t posOne = std::bit_cast<uint64_t>(1.0);
	__m256d infOverNegOne, supSubOne;
	std::array<Trinary, 4> def = WithinDomain<negOne, posOne>(x.infs, x.sups, &infOverNegOne, &supSubOne);

	// Blend in -infinity and infinity
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d negPiHalf = _mm256_set1_pd(-Infinity);
	__m256d posPiHalf = _mm256_set1_pd(Infinity);
	newInfs = _mm256_blendv_pd(negPiHalf, newInfs, infOverNegOne);
	newSups = _mm256_blendv_pd(posPiHalf, newSups, supSubOne);

	// Update allDef
	uint32_t containerMask = (1 << x.intNum) - 1;
	bool allDef = (~_mm256_movemask_pd(_mm256_and_pd(infOverNegOne, supSubOne)) & containerMask) ? false : x.allDef;

	return Reduce4(newInfs, newSups, def.data(), allDef, x.allCont, x.intNum);
}

} // End namespace hotia