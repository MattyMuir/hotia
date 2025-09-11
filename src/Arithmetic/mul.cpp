#include "mul.h"

#include "../Utility/nudge.h"
#include "../Reduction/reduction.h"
#include "../Pairwise/pairwise42.h"
#include "../Utility/PackPair.h"

namespace hotia
{

inline std::pair<__m256d, __m256d> ArgMin(__m256d x0, __m256d x1, __m256d y0, __m256d y1)
{
	__m256d is0 = _mm256_cmp_pd(y0, y1, LESS);
	return { _mm256_blendv_pd(x1, x0, is0), _mm256_min_pd(y0, y1) };
}

inline std::pair<__m256d, __m256d> ArgMin(__m256d x0, __m256d x1, __m256d x2, __m256d x3,
	__m256d y0, __m256d y1, __m256d y2, __m256d y3)
{
	auto [xm0, m0] = ArgMin(x0, x1, y0, y1);
	auto [xm1, m1] = ArgMin(x2, x3, y2, y3);
	return ArgMin(xm0, xm1, m0, m1);
}

inline std::pair<__m256d, __m256d> ArgMax(__m256d x0, __m256d x1, __m256d y0, __m256d y1)
{
	__m256d is0 = _mm256_cmp_pd(y0, y1, GREATER);
	return { _mm256_blendv_pd(x1, x0, is0), _mm256_max_pd(y0, y1) };
}

inline std::pair<__m256d, __m256d> ArgMax(__m256d x0, __m256d x1, __m256d x2, __m256d x3,
	__m256d y0, __m256d y1, __m256d y2, __m256d y3)
{
	auto [xm0, m0] = ArgMax(x0, x1, y0, y1);
	auto [xm1, m1] = ArgMax(x2, x3, y2, y3);
	return ArgMax(xm0, xm1, m0, m1);
}

inline std::pair<__m256d, __m256d> Multiply(__m256d x, __m256d y)
{
	__m256d prod = _mm256_mul_pd(x, y);
	__m256d isNan = IsNaN(prod);
	__m256d err = _mm256_fmsub_pd(x, y, prod);
	return { _mm256_andnot_pd(isNan, prod), err };
}

struct MulSimd
{
	PackPair operator()(__m256d aInfs, __m256d aSups, __m256d bInfs, __m256d bSups) const
	{
		auto [m0, m0err] = Multiply(aInfs, bInfs);
		auto [m1, m1err] = Multiply(aInfs, bSups);
		auto [m2, m2err] = Multiply(aSups, bInfs);
		auto [m3, m3err] = Multiply(aSups, bSups);

		auto [infsErr, newInfs] = ArgMin(m0err, m1err, m2err, m3err, m0, m1, m2, m3);
		auto [supsErr, newSups] = ArgMax(m0err, m1err, m2err, m3err, m0, m1, m2, m3);

		__m256d zero = _mm256_setzero_pd();
		newInfs = _mm256_blendv_pd(newInfs, Prev(newInfs), _mm256_cmp_pd(infsErr, zero, LESS));
		newSups = _mm256_blendv_pd(newSups, Next(newSups), _mm256_cmp_pd(supsErr, zero, GREATER));

		return { newInfs, newSups };
	}
};

Interval operator*(const Interval& a, const Interval& b)
{
	return mul(a, b);
}

Interval mul(const Interval& a, const Interval& b)
{
	HANDLE_EMPTY2(a, b);
	DISPATCH_SCALAR2(mul, a, b);

	// Multiplication
	__m256d infs[4], sups[4];
	Pairwise42<MulSimd>(infs, sups, a.infs, a.sups, b.infs, b.sups, a.intNum, b.intNum);

	// Property tracking
	std::array<Trinary, 16> newDef;
	bool allDef = a.allDef && b.allDef;
	bool allCont = a.allCont && b.allCont;

	size_t idx = 0;
	for (size_t aIdx = 0; aIdx < a.intNum; aIdx++)
	{
		for (size_t bIdx = 0; bIdx < b.intNum; bIdx++)
		{
			newDef[idx] = a.def[aIdx] && b.def[bIdx];
			idx++;
		}
	}

	// Reduction
	return Reduce(infs, sups, newDef, allDef, allCont, a.intNum * b.intNum);
}

Interval MulZero(const Interval& a)
{
	size_t intNum = (a.Num() > 0) ? 1 : 0;
	return Interval{ _mm256_setzero_pd(), _mm256_setzero_pd(), intNum, { a.Def(), F, F, F }, a.allDef, a.allCont };
}

Interval operator*(const Interval& a, double d)
{
	return mul(a, d);
}

Interval operator*(double d, const Interval& a)
{
	return mul(a, d);
}

Interval mul(const Interval& a, double d)
{
	if (d == 0)
		return MulZero(a);

	HANDLE_EMPTY(a);

	__m256d dPack = _mm256_set1_pd(d);
	__m256d newInfs, newSups;
	if (d < 0)
	{
		newInfs = _mm256_mul_pd(a.sups, dPack);
		newSups = _mm256_mul_pd(a.infs, dPack);

		__m256d zero = _mm256_setzero_pd();
		__m256d infsErr = _mm256_fmsub_pd(a.sups, dPack, newInfs);
		__m256d supsErr = _mm256_fmsub_pd(a.infs, dPack, newSups);
		newInfs = _mm256_blendv_pd(newInfs, Prev(newInfs), _mm256_cmp_pd(infsErr, zero, LESS));
		newSups = _mm256_blendv_pd(newSups, Next(newSups), _mm256_cmp_pd(supsErr, zero, GREATER));
	}
	else
	{
		newInfs = _mm256_mul_pd(a.infs, dPack);
		newSups = _mm256_mul_pd(a.sups, dPack);

		__m256d zero = _mm256_setzero_pd();
		__m256d infsErr = _mm256_fmsub_pd(a.infs, dPack, newInfs);
		__m256d supsErr = _mm256_fmsub_pd(a.sups, dPack, newSups);
		newInfs = _mm256_blendv_pd(newInfs, Prev(newInfs), _mm256_cmp_pd(infsErr, zero, LESS));
		newSups = _mm256_blendv_pd(newSups, Next(newSups), _mm256_cmp_pd(supsErr, zero, GREATER));
	}

	return Interval{ newInfs, newSups, a.intNum, a.def, a.allDef, a.allCont };
}

Interval mul(double d, const Interval& a)
{
	return mul(a, d);
}

} // End namespace hotia