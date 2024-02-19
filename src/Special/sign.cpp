#include "sign.h"

#include "../Utility/macros.h"

namespace hotia
{

Interval sign(const Interval& x)
{
	/*
	__m256d zero = _mm256_setzero_pd();
	__m256d hasNeg = _mm256_cmp_pd(x.infs, zero, LESS);
	__m256d hasPos = _mm256_cmp_pd(x.sups, zero, GREATER);

	__m256d hasZero = _mm256_cmp_pd(x.infs, zero, EQUAL);
	hasZero = _mm256_or_pd(hasZero, _mm256_cmp_pd(x.sups, zero, EQUAL));
	__m256d spanning = _mm256_and_pd(hasNeg, hasPos);
	hasZero = _mm256_or_pd(hasZero, spanning);

	uint32_t containerMask = (1 << x.intNum) - 1;
	bool hasAnyNeg = _mm256_movemask_pd(hasNeg) & containerMask;
	bool hasAnyPos = _mm256_movemask_pd(hasPos) & containerMask;
	bool hasAnyZero = _mm256_movemask_pd(hasZero) & containerMask;
	*/

	double infsMem[4], supsMem[4];
	_mm256_storeu_pd(infsMem, x.infs);
	_mm256_storeu_pd(supsMem, x.sups);

	bool hasAnyNeg = false;
	bool hasAnyPos = false;
	bool hasAnyZero = false;
	Trinary negDef = AndOrInvariant;
	Trinary posDef = AndOrInvariant;
	Trinary zeroDef = AndOrInvariant;
	for (size_t i = 0; i < x.intNum; i++)
	{
		// Categorize interval
		bool hasNeg = (infsMem[i] < 0);
		bool hasPos = (supsMem[i] > 0);
		bool hasZero = (infsMem[i] == 0.0 || supsMem[i] == 0) || (hasNeg && hasPos);

		// Blend def properties into output
		if (hasNeg) negDef = Trinary::AndOr(negDef, x.def[i]);
		if (hasPos) posDef = Trinary::AndOr(posDef, x.def[i]);
		if (hasZero) zeroDef = Trinary::AndOr(zeroDef, x.def[i]);

		hasAnyNeg |= hasNeg;
		hasAnyPos |= hasPos;
		hasAnyZero |= hasZero;
	}

	std::array<Trinary, 4> newDef;
	std::array<Trinary, 4> newCont{ T, T, T, T };

	size_t writeIdx = 0;
	if (hasAnyNeg)
	{
		infsMem[writeIdx] = -1;
		supsMem[writeIdx] = -1;
		newDef[writeIdx] = negDef;
		writeIdx++;
	}
	if (hasAnyZero)
	{
		infsMem[writeIdx] = 0.0;
		supsMem[writeIdx] = 0.0;
		newDef[writeIdx] = zeroDef;
		writeIdx++;
	}
	if (hasAnyPos)
	{
		infsMem[writeIdx] = 1.0;
		supsMem[writeIdx] = 1.0;
		newDef[writeIdx] = posDef;
		writeIdx++;
	}

	return Interval{ _mm256_loadu_pd(infsMem), _mm256_loadu_pd(supsMem), writeIdx, newDef, newCont };
}

} // End namespace hotia