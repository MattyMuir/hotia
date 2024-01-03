#include "pairwisemul.h"

#include "../Utility/unreachable.h"
#include "../Utility/macros.h"

namespace hotia
{

__m256d Multiply(__m256d a, __m256d b)
{
	__m256d mul = _mm256_mul_pd(a, b);
	__m256d aIsZero = _mm256_cmp_pd(a, _mm256_setzero_pd(), EQUAL);
	__m256d bIsZero = _mm256_cmp_pd(b, _mm256_setzero_pd(), EQUAL);
	__m256d hasZero = _mm256_or_pd(aIsZero, bIsZero);
	mul = _mm256_andnot_pd(hasZero, mul);
	return mul;
}

PackPair SimdMultiply(__m256d aInfs, __m256d aSups, __m256d bInfs, __m256d bSups)
{
	__m256d m1 = Multiply(aInfs, bInfs);
	__m256d m2 = Multiply(aInfs, bSups);
	__m256d m3 = Multiply(aSups, bInfs);
	__m256d m4 = Multiply(aSups, bSups);

	__m256d inf = _mm256_min_pd(_mm256_min_pd(m1, m2), _mm256_min_pd(m3, m4));
	__m256d sup = _mm256_max_pd(_mm256_max_pd(m1, m2), _mm256_max_pd(m3, m4));

	return { inf, sup };
}

void PairwiseMultiply(__m256d* infsOut, __m256d* supsOut, __m256d aInfs, __m256d aSups, __m256d bInfs, __m256d bSups, size_t aNum, size_t bNum)
{
	size_t nums = (bNum - 1) + (aNum - 1) * 4;

	switch (nums)
	{
	break; case 0b00'00: DoPairwiseMultiply<1, 1>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);
	break; case 0b00'01: DoPairwiseMultiply<1, 2>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);
	break; case 0b00'10: DoPairwiseMultiply<1, 3>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);
	break; case 0b00'11: DoPairwiseMultiply<1, 4>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);

	break; case 0b01'00: DoPairwiseMultiply<2, 1>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);
	break; case 0b01'01: DoPairwiseMultiply<2, 2>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);
	break; case 0b01'10: DoPairwiseMultiply<2, 3>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);
	break; case 0b01'11: DoPairwiseMultiply<2, 4>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);

	break; case 0b10'00: DoPairwiseMultiply<3, 1>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);
	break; case 0b10'01: DoPairwiseMultiply<3, 2>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);
	break; case 0b10'10: DoPairwiseMultiply<3, 3>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);
	break; case 0b10'11: DoPairwiseMultiply<3, 4>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);

	break; case 0b11'00: DoPairwiseMultiply<4, 1>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);
	break; case 0b11'01: DoPairwiseMultiply<4, 2>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);
	break; case 0b11'10: DoPairwiseMultiply<4, 3>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);
	break; case 0b11'11: DoPairwiseMultiply<4, 4>(infsOut, supsOut, aInfs, aSups, bInfs, bSups);

	break; default: unreachable;
	}
}

} // End namespace hotia