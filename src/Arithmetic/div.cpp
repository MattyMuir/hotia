#include "div.h"

#include "mul.h"
#include "../Utility/nudge.h"
#include "../Utility/domain.h"

namespace hotia
{

Interval operator/(const Interval& a, const Interval& b)
{
	return div(a, b);
}

Interval operator/(const Interval& a, double d)
{
	return div(a, d);
}

Interval operator/(double d, const Interval& a)
{
	return div(d, a);
}

Interval div(const Interval& a, const Interval& b)
{
	HANDLE_EMPTY2(a, b);
	DISPATCH_SCALAR2(div, a, b);
	if (a.intNum + b.intNum == 2) return div1(a, b);
	return a * Reciprocal(b);
}

static inline __m128d MinNanfree(__m128d a, __m128d b)
{
	__m128d aNotNan = _mm_cmp_pd(a, a, EQUAL);
	__m128d bNotNan = _mm_cmp_pd(b, b, EQUAL);
	__m128d infinity = _mm_set1_pd(INFINITY);
	a = _mm_blendv_pd(infinity, a, aNotNan);
	b = _mm_blendv_pd(infinity, b, bNotNan);
	return _mm_min_pd(a, b);
}

static inline __m128d MaxNanfree(__m128d a, __m128d b)
{
	__m128d aNotNan = _mm_cmp_pd(a, a, EQUAL);
	__m128d bNotNan = _mm_cmp_pd(b, b, EQUAL);
	__m128d negInfinity = _mm_set1_pd(-INFINITY);
	a = _mm_blendv_pd(negInfinity, a, aNotNan);
	b = _mm_blendv_pd(negInfinity, b, bNotNan);
	return _mm_max_pd(a, b);
}

Interval div1(const Interval& a, const Interval& b)
{
	// Constants
	__m256d zero = _mm256_setzero_pd();
	__m256d aSupMask = _mm256_setr_pd(0.0, 0.0, -0.0, -0.0);
	__m256d bSupMask = _mm256_setr_pd(0.0, -0.0, 0.0, -0.0);
	__m256d signMask = _mm256_set1_pd(-0.0);
	__m256d negInfinity = _mm256_set1_pd(-INFINITY);
	__m256d infinity = _mm256_set1_pd(INFINITY);

	// Shuffle a and b to produce all possible multiplication pairings
	// [ii, is, si, ss]
	__m256d aShuf = _mm256_unpacklo_pd(a.infs, a.sups);
	aShuf = _mm256_permute4x64_pd(aShuf, 0b01'01'00'00); // iiss
	__m256d bShuf = _mm256_unpacklo_pd(b.infs, b.sups);
	bShuf = _mm256_permute4x64_pd(bShuf, 0b01'00'01'00); // isis

	// Zero infs must be +0.0 and zero sups must be -0.0
	__m256d aZero = _mm256_cmp_pd(aShuf, zero, EQUAL);
	aShuf = _mm256_blendv_pd(aShuf, aSupMask, aZero);
	__m256d bZero = _mm256_cmp_pd(bShuf, zero, EQUAL);
	bShuf = _mm256_blendv_pd(bShuf, bSupMask, bZero);

	// Compute divs and errors
	__m256d divs = _mm256_div_pd(aShuf, bShuf);
	__m256d err = _mm256_fmsub_pd(divs, bShuf, aShuf);
	err = _mm256_xor_pd(err, _mm256_and_pd(bShuf, signMask));
	err = _mm256_and_pd(err, _mm256_cmp_pd(err, err, EQUAL));
	err = _mm256_sub_pd(zero, err);

	// Determine which values are possible infs/sups
	__m128d divLo = _mm256_castpd256_pd128(divs);
	__m128d divHi = _mm256_extractf128_pd(divs, 1);
	__m128d less = _mm_cmp_pd(divLo, divHi, LESS);
	__m128d geq = _mm_cmp_pd(divLo, divHi, GREATER_EQUAL);
	__m256d isSup = _mm256_insertf128_pd(_mm256_castpd128_pd256(geq), less, 1);

	// Conditional nudging based on error sign and endpoint direction
	__m256d errPos = _mm256_cmp_pd(err, _mm256_setzero_pd(), GREATER);
	__m256d nudgeDir = _mm256_andnot_pd(_mm256_xor_pd(errPos, isSup), err);
	divs = CNudge(divs, nudgeDir);

	// Horizontal minmax reduction for final infs and sups
	divLo = _mm256_castpd256_pd128(divs);
	divHi = _mm256_extractf128_pd(divs, 1);
	__m128d mins = MinNanfree(divLo, divHi);
	__m128d maxs = MaxNanfree(divLo, divHi);
	__m256d infs = _mm256_castpd128_pd256(_mm_min_sd(mins, _mm_shuffle_pd(mins, mins, 0b01)));
	__m256d sups = _mm256_castpd128_pd256(_mm_max_sd(maxs, _mm_shuffle_pd(maxs, maxs, 0b01)));

	// Spanning
	__m256d bilt = _mm256_cmp_pd(b.infs, zero, LESS);
	__m256d bsgt = _mm256_cmp_pd(b.sups, zero, GREATER);
	__m256d bspan = _mm256_and_pd(bilt, bsgt);
	infs = _mm256_blendv_pd(infs, negInfinity, bspan);
	sups = _mm256_blendv_pd(sups, infinity, bspan);

	// Splitting
	__m256d aigt = _mm256_cmp_pd(a.infs, zero, GREATER);
	__m256d aslt = _mm256_cmp_pd(a.sups, zero, LESS);
	__m256d splitting = _mm256_and_pd(bspan, _mm256_or_pd(aigt, aslt));
	int64_t iSplitting = DBL_TO_I64(splitting);
	if (iSplitting)
	{
		__m128d splitInfs1 = _mm_unpacklo_pd(_mm256_castpd256_pd128(negInfinity), divHi);
		__m128d splitInfs2 = _mm_unpackhi_pd(_mm256_castpd256_pd128(negInfinity), divLo);
		__m128d splitSups1 = _mm_unpackhi_pd(divHi, _mm256_castpd256_pd128(infinity));
		__m128d splitSups2 = _mm_unpacklo_pd(divLo, _mm256_castpd256_pd128(infinity));

		infs = _mm256_castpd128_pd256(_mm_max_pd(splitInfs1, splitInfs2));
		sups = _mm256_castpd128_pd256(_mm_min_pd(splitSups1, splitSups2));
	}

	// Property tracking
	__m256d bigt = _mm256_cmp_pd(b.infs, zero, GREATER);
	__m256d bslt = _mm256_cmp_pd(b.sups, zero, LESS);
	int32_t newDefInf = DBL_TO_I32(_mm256_or_pd(bigt, bslt));
	int32_t newDefSup = DBL_TO_I32(_mm256_or_pd(bilt, bsgt));
	int32_t newDef = std::bit_cast<int32_t>(a.def) & std::bit_cast<int32_t>(b.def);
	int32_t domainDef = (newDefSup & 0b10) - newDefInf;
	newDef &= domainDef;
	newDef = newDef | (newDef << 8);
	size_t newIntNum = (int64_t)1 - iSplitting;
	newIntNum = newDef ? newIntNum : 0;
	bool newAllDef = (bool)(a.allDef & b.allDef & newDefInf);
	bool newAllCont = (bool)(a.allCont & b.allCont & !iSplitting);

	return Interval{
		infs,
		sups,
		newIntNum,
		std::bit_cast<std::array<Trinary, 4>>(newDef),
		newAllDef,
		newAllCont
	};
}

Interval div(const Interval& a, double d)
{
	HANDLE_EMPTY(a);
	if (d == 0.0) return Interval::Empty();
	__m256d dPack = _mm256_set1_pd(d);

	__m256d newInfs, newSups;
	if (d < 0)
	{
		newInfs = Prev(_mm256_div_pd(a.sups, dPack));
		newSups = Next(_mm256_div_pd(a.infs, dPack));
	}
	else
	{
		newInfs = Prev(_mm256_div_pd(a.infs, dPack));
		newSups = Next(_mm256_div_pd(a.sups, dPack));
	}

	return Interval{ newInfs, newSups, a.intNum, a.def, a.allDef, a.allCont };
}

Interval div(double d, const Interval& a)
{
	HANDLE_EMPTY(a);
	Interval ret = d * Reciprocal(a);
	ret.infs = Prev(ret.infs);
	ret.sups = Next(ret.sups);
	return ret;
}

} // End namespace hotia