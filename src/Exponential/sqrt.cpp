#include "sqrt.h"

#include <array>
#include <bit>

#include "../Utility/extract.h"
#include "../Utility/macros.h"
#include "../Utility/nudge.h"
#include "../Unary/interleave.h"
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

Interval sqrt(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Compute square roots
	__m256d newInfs, newSups;
	UnaryInterleave<SqrtSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);
	newInfs = Prev(newInfs);
	newSups = Next(newSups);

	// Determine properties
	std::array<Trinary, 4> def = ToDef(x.infs, x.sups);

	// Blend in zero
	__m256d zero = _mm256_setzero_pd();
	__m256d infNeg = _mm256_cmp_pd(x.infs, zero, LESS);
	newInfs = _mm256_blendv_pd(newInfs, zero, infNeg);

	bool allDef = _mm256_movemask_pd(infNeg) ? false : x.allDef;

	return Reduce4(newInfs, newSups, (Trinary*)def.data(), allDef, x.allCont, x.intNum);
}

} // End namespace hotia