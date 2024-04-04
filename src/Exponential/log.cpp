#include "log.h"

#include <array>
#include <bit>
#include <limits>

#define SLEEF_STATIC_LIBS
#include <sleef.h>

#include "../Utility/extract.h"
#include "../Utility/macros.h"
#include "../Utility/nudge.h"
#include "../Utility/domain.h"
#include "../Interleave/interleave.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

struct LogSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_logd4_u35avx2(x);
	}
};

Interval log(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Compute logs
	__m256d newInfs, newSups;
	UnaryInterleave<LogSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

	// Nudging
	static constexpr uint64_t nudgeFactor = std::bit_cast<uint64_t>(3.885780586188048e-16);
	newInfs = MulPrev<nudgeFactor>(newInfs);
	newSups = MulNext<nudgeFactor>(newSups);

	// Determine properties
	__m256d zero = _mm256_setzero_pd();
	__m256d infPos = _mm256_cmp_pd(x.infs, zero, GREATER_EQUAL);
	__m256d supPos = _mm256_cmp_pd(x.sups, zero, GREATER_EQUAL);
	std::array<Trinary, 4> def = PackToTrinaries(infPos, supPos);

	// Blend in -Infinity
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d negInfinity = _mm256_set1_pd(-Infinity);
	newInfs = _mm256_blendv_pd(negInfinity, newInfs, infPos);

	// Update allDef
	uint32_t containerMask = (1 << x.intNum) - 1;
	bool allDef = (~_mm256_movemask_pd(infPos) & containerMask) ? false : x.allDef;

	return Reduce4(newInfs, newSups, def.data(), allDef, x.allCont, x.intNum);
}

} // End namespace hotia