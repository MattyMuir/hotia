#include "log.h"

#include <array>
#include <bit>
#include <limits>

#define SLEEF_STATIC_LIBS
#include <sleef.h>

#include "../Utility/extract.h"
#include "../Utility/macros.h"
#include "../Utility/nudge.h"
#include "../Unary/interleave.h"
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

static inline std::array<Trinary, 4> ToDef(__m256d infs, __m256d sups)
{
	__m256d zero = _mm256_setzero_pd();

	__m256d infPos = _mm256_cmp_pd(infs, zero, GREATER_EQUAL);
	__m256d supPos = _mm256_cmp_pd(sups, zero, GREATER_EQUAL);

	uint32_t ipm = _mm256_movemask_pd(infPos);
	uint32_t spm = _mm256_movemask_pd(supPos);

	uint32_t defInfs = ipm + (ipm << 7) + (ipm << 14) + (ipm << 21);
	uint32_t defSups = (spm << 1) + (spm << 8) + (spm << 15) + (spm << 22);

	uint32_t newDef = (defInfs & 0x01'01'01'01) | (defSups & 0x02'02'02'02);
	return std::bit_cast<std::array<Trinary, 4>>(newDef);
}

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
	std::array<Trinary, 4> def = ToDef(x.infs, x.sups);

	// Blend in -Infinity
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d zero = _mm256_setzero_pd();
	__m256d negInfinity = _mm256_set1_pd(-Infinity);
	__m256d infNeg = _mm256_cmp_pd(x.infs, zero, LESS);
	newInfs = _mm256_blendv_pd(newInfs, negInfinity, infNeg);

	bool allDef = _mm256_movemask_pd(infNeg) ? false : x.allDef;

	return Reduce4(newInfs, newSups, def.data(), allDef, x.allCont, x.intNum);
}

} // End namespace hotia