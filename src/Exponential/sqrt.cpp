#include "sqrt.h"

#include <array>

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

Interval sqrt(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Compute square roots
	__m256d newInfs, newSups;
	UnaryInterleave<SqrtSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);
	newInfs = Prev(newInfs);
	newSups = Next(newSups);

	// Determine properties
	std::array<uint8_t, 4> def{ 0b11, 0b11, 0b11, 0b11 };
	for (size_t i = 0; i < x.intNum; i++)
	{
		if (EXTRACT(x.infs, i) < 0.0) def[i] &= 0b10;
		if (EXTRACT(x.sups, i) < 0.0) def[i] &= 0b01;
	}

	// Blend in zero
	__m256d zero = _mm256_setzero_pd();
	__m256d infNeg = _mm256_cmp_pd(x.infs, zero, LESS);
	newInfs = _mm256_blendv_pd(newInfs, zero, infNeg);

	bool allDef = _mm256_movemask_pd(infNeg) ? false : x.allDef;

	return Reduce4(newInfs, newSups, (Trinary*)def.data(), allDef, x.allCont, x.intNum);
}

} // End namespace hotia