#include "nudge.h"

#include <cstdint>
#include <cmath>
#include <limits>

namespace hotia
{

static constexpr double Infinity = std::numeric_limits<double>::infinity();

__m256d Abs(__m256d x)
{
    __m256d signMask = _mm256_castsi256_pd(_mm256_set1_epi64x(0x7fff'ffff'ffff'ffff));
    return _mm256_and_pd(x, signMask);
}

__m256d IsFinite(__m256d x)
{
    __m256d absP = Abs(x);
    __m256d infPack = _mm256_set1_pd(Infinity);
    return _mm256_cmp_pd(absP, infPack, NOT_EQUAL);
}

__m256d IsNotFinite(__m256d x)
{
    __m256d absP = Abs(x);
    __m256d infPack = _mm256_set1_pd(Infinity);
    return _mm256_cmp_pd(absP, infPack, EQUAL_NAN_TRUE);
}

__m256d IsInfinity(__m256d x)
{
    return _mm256_cmp_pd(x, _mm256_set1_pd(Infinity), EQUAL);
}

__m128d IsInfinity(__m128d x)
{
    return _mm_cmp_pd(x, _mm_set1_pd(Infinity), EQUAL);
}

__m256d IsNegInfinity(__m256d x)
{
    return _mm256_cmp_pd(x, _mm256_set1_pd(-Infinity), EQUAL);
}

__m256d IsNaN(__m256d x)
{
    return _mm256_cmp_pd(x, x, UNORDERED);
}

__m256d IsDenorm(__m256d x)
{
    static constexpr double min = std::numeric_limits<double>::min();
    __m256d isDenorm = _mm256_cmp_pd(Abs(x), _mm256_set1_pd(min), LESS);
    isDenorm = _mm256_and_pd(isDenorm, _mm256_cmp_pd(x, _mm256_setzero_pd(), NOT_EQUAL));
    return isDenorm;
}

double Next(double x)
{
    return std::nextafter(x, Infinity);
}

double Prev(double x)
{
    return std::nextafter(x, -Infinity);
}

__m256d Next(__m256d x)
{
    __m256i one = _mm256_set1_epi64x(1);

    // Prepare increment
    __m256d isNeg = _mm256_cmp_pd(x, _mm256_setzero_pd(), LESS);
    __m256i incr = _mm256_or_si256(one, DBL_TO_INT(isNeg));
    incr = _mm256_andnot_si256(DBL_TO_INT(IsInfinity(x)), incr);

    // Sign flip for -0.0
    __m256i negZero = _mm256_set1_epi64x(0x8000'0000'0000'0000);
    __m256i isNegZero = _mm256_cmpeq_epi64(DBL_TO_INT(x), negZero);
    __m256i signFlip = _mm256_slli_epi64(isNegZero, 63);
    x = _mm256_xor_pd(x, INT_TO_DBL(signFlip));

    return INT_TO_DBL(_mm256_add_epi64(DBL_TO_INT(x), incr));
}

__m256d Prev(__m256d x)
{
    __m256i one = _mm256_set1_epi64x(1);

    // Prepare increment
    __m256d isPos = _mm256_cmp_pd(x, _mm256_setzero_pd(), GREATER);
    __m256i incr = _mm256_or_si256(one, DBL_TO_INT(isPos));
    incr = _mm256_andnot_si256(DBL_TO_INT(IsNegInfinity(x)), incr);

    // Sign flip for 0.0
    __m256i zero = _mm256_setzero_si256();
    __m256i isZero = _mm256_cmpeq_epi64(DBL_TO_INT(x), zero);
    __m256i signFlip = _mm256_slli_epi64(isZero, 63);
    x = _mm256_xor_pd(x, INT_TO_DBL(signFlip));

    return INT_TO_DBL(_mm256_add_epi64(DBL_TO_INT(x), incr));
}

double NextPZ(double x)
{
    if (x == 0) return x;

    return Next(x);
}

double PrevPZ(double x)
{
    if (x == 0) return x;

    return Prev(x);
}

__m256d NextPZ(__m256d x)
{
    __m256i one = _mm256_set1_epi64x(1);

    // Prepare increment
    __m256d isNeg = _mm256_cmp_pd(x, _mm256_setzero_pd(), LESS);
    __m256i incr = _mm256_or_si256(one, DBL_TO_INT(isNeg));
    incr = _mm256_andnot_si256(DBL_TO_INT(IsInfinity(x)), incr);

    // Zero increment for zero
    __m256d zero = _mm256_setzero_pd();
    __m256d isZero = _mm256_cmp_pd(x, zero, EQUAL);
    incr = _mm256_andnot_si256(DBL_TO_INT(isZero), incr);

    return INT_TO_DBL(_mm256_add_epi64(DBL_TO_INT(x), incr));
}

__m256d PrevPZ(__m256d x)
{
    __m256i one = _mm256_set1_epi64x(1);

    // Prepare increment
    __m256d isPos = _mm256_cmp_pd(x, _mm256_setzero_pd(), GREATER);
    __m256i incr = _mm256_or_si256(one, DBL_TO_INT(isPos));
    incr = _mm256_andnot_si256(DBL_TO_INT(IsNegInfinity(x)), incr);

    // Zero increment for zero
    __m256d zero = _mm256_setzero_pd();
    __m256d isZero = _mm256_cmp_pd(x, zero, EQUAL);
    incr = _mm256_andnot_si256(DBL_TO_INT(isZero), incr);

    return INT_TO_DBL(_mm256_add_epi64(DBL_TO_INT(x), incr));
}

__m256d BigNext(__m256d x)
{
    __m256d nudged = Next(x);
    static constexpr double NudgeFactor = 3.3306690738754696e-16;
    return MulNextPZ(NudgeFactor, nudged);
}

__m256d BigPrev(__m256d x)
{
    __m256d nudged = Prev(x);
    static constexpr double NudgeFactor = 3.3306690738754696e-16;
    return MulPrevPZ(NudgeFactor, nudged);
}

__m256d CNudge(__m256d x, __m256d dir)
{
    // Constants
    __m256i one = _mm256_set1_epi64x(1);
    __m256d signMask = _mm256_set1_pd(-0.0);
    __m256d zero = _mm256_setzero_pd();

    // Prepare increment
    __m256d dirBit = _mm256_and_pd(dir, signMask);
    __m256d xorDir = _mm256_xor_pd(x, dirBit);
    __m256i incr = _mm256_castpd_si256(_mm256_cmp_pd(xorDir, zero, LESS));
    incr = _mm256_or_si256(incr, one);

    // If sign is zero, increment is zero
    __m256d signZero = _mm256_cmp_pd(dir, zero, 0);
    incr = _mm256_andnot_si256(_mm256_castpd_si256(signZero), incr);

    // Do not nudge infinity
    incr = _mm256_andnot_si256(_mm256_castpd_si256(IsInfinity(xorDir)), incr);

    // Sign flip for -0.0 and 0.0
    __m256i needsFlipping = _mm256_cmpeq_epi64(_mm256_castpd_si256(xorDir), _mm256_castpd_si256(signMask));
    __m256i flipMask = _mm256_slli_epi64(needsFlipping, 63);
    x = _mm256_xor_pd(x, _mm256_andnot_pd(signZero, _mm256_castsi256_pd(flipMask)));

    return _mm256_castsi256_pd(_mm256_add_epi64(_mm256_castpd_si256(x), incr));
}

__m128d PrevNext(__m128d x)
{
    // Constants
    __m128i one = _mm_set1_epi64x(1);
    __m128d signMask = _mm_set1_pd(-0.0);
    __m128d zero = _mm_setzero_pd();
    __m128d dir = _mm_setr_pd(-0.0, 0.0);

    // Prepare increment
    __m128d xorSign = _mm_xor_pd(x, dir);
    __m128i incr = _mm_castpd_si128(_mm_cmp_pd(xorSign, zero, LESS));
    incr = _mm_or_si128(incr, one);

    // Do not nudge infinity
    incr = _mm_andnot_si128(_mm_castpd_si128(IsInfinity(xorSign)), incr);

    // Sign flip for -0.0 and 0.0
    __m128i needsFlipping = _mm_cmpeq_epi64(_mm_castpd_si128(xorSign), _mm_castpd_si128(signMask));
    __m128i flipMask = _mm_slli_epi64(needsFlipping, 63);
    x = _mm_xor_pd(x, _mm_castsi128_pd(flipMask));

    return _mm_castsi128_pd(_mm_add_epi64(_mm_castpd_si128(x), incr));
}

__m256d MulNextPZ(double NudgeFactor, __m256d x)
{
    double posFac = 1.0 + NudgeFactor;
    double negFac = 1.0 - NudgeFactor;

    // Multiplicative nudging
    __m256d posPack = _mm256_set1_pd(posFac);
    __m256d negPack = _mm256_set1_pd(negFac);
    __m256d isNeg = _mm256_cmp_pd(x, _mm256_setzero_pd(), LESS);
    __m256d scale = _mm256_blendv_pd(posPack, negPack, isNeg);
    __m256d nudged0 = _mm256_mul_pd(x, scale);

    // Regular nudging
    __m256i one = _mm256_set1_epi64x(1);
    __m256i incr = _mm256_or_si256(one, DBL_TO_INT(isNeg));
    __m256d nudged1 = INT_TO_DBL(_mm256_add_epi64(DBL_TO_INT(x), incr));

    // Blend nudging
    __m256d isDenorm = IsDenorm(x);
    __m256d nudged = _mm256_blendv_pd(nudged0, nudged1, isDenorm);

    // Deal with -Infinity
    static constexpr double Lowest = std::numeric_limits<double>::lowest();
    nudged = _mm256_blendv_pd(nudged, _mm256_set1_pd(Lowest), IsNegInfinity(x));

    return nudged;
}

__m256d MulPrevPZ(double NudgeFactor, __m256d x)
{
    double posFac = 1.0 - NudgeFactor;
    double negFac = 1.0 + NudgeFactor;

    // Multiplicative nudging
    __m256d posPack = _mm256_set1_pd(posFac);
    __m256d negPack = _mm256_set1_pd(negFac);
    __m256d isPos = _mm256_cmp_pd(x, _mm256_setzero_pd(), GREATER);
    __m256d scale = _mm256_blendv_pd(negPack, posPack, isPos);
    __m256d nudged0 = _mm256_mul_pd(x, scale);

    // Regular nudging
    __m256i one = _mm256_set1_epi64x(1);
    __m256i incr = _mm256_or_si256(one, DBL_TO_INT(isPos));
    __m256d nudged1 = INT_TO_DBL(_mm256_add_epi64(DBL_TO_INT(x), incr));

    // Blend nudging
    __m256d isDenorm = IsDenorm(x);
    __m256d nudged = _mm256_blendv_pd(nudged0, nudged1, isDenorm);

    // Deal with Infinity
    static constexpr double Highest = std::numeric_limits<double>::max();
    nudged = _mm256_blendv_pd(nudged, _mm256_set1_pd(Highest), IsInfinity(x));

    return nudged;
}

__m256d MulNextPZ(__m256d NudgeFactor, __m256d x)
{
    __m256d one = _mm256_set1_pd(1.0);

    // Multiplicative nudging
    __m256d posPack = _mm256_add_pd(one, NudgeFactor);
    __m256d negPack = _mm256_sub_pd(one, NudgeFactor);
    __m256d isNeg = _mm256_cmp_pd(x, _mm256_setzero_pd(), LESS);
    __m256d scale = _mm256_blendv_pd(posPack, negPack, isNeg);
    __m256d nudged0 = _mm256_mul_pd(x, scale);

    // Regular nudging
    __m256i oneI = _mm256_set1_epi64x(1);
    __m256i incr = _mm256_or_si256(oneI, DBL_TO_INT(isNeg));
    __m256d nudged1 = INT_TO_DBL(_mm256_add_epi64(DBL_TO_INT(x), incr));

    // Blend nudging
    __m256d isDenorm = IsDenorm(x);
    __m256d nudged = _mm256_blendv_pd(nudged0, nudged1, isDenorm);

    // Deal with -Infinity
    static constexpr double Lowest = std::numeric_limits<double>::lowest();
    nudged = _mm256_blendv_pd(nudged, _mm256_set1_pd(Lowest), IsNegInfinity(x));

    return nudged;
}

__m256d MulPrevPZ(__m256d NudgeFactor, __m256d x)
{
    __m256d one = _mm256_set1_pd(1.0);

    // Multiplicative nudging
    __m256d posPack = _mm256_sub_pd(one, NudgeFactor);
    __m256d negPack = _mm256_add_pd(one, NudgeFactor);
    __m256d isPos = _mm256_cmp_pd(x, _mm256_setzero_pd(), GREATER);
    __m256d scale = _mm256_blendv_pd(negPack, posPack, isPos);
    __m256d nudged0 = _mm256_mul_pd(x, scale);

    // Regular nudging
    __m256i oneI = _mm256_set1_epi64x(1);
    __m256i incr = _mm256_or_si256(oneI, DBL_TO_INT(isPos));
    __m256d nudged1 = INT_TO_DBL(_mm256_add_epi64(DBL_TO_INT(x), incr));

    // Blend nudging
    __m256d isDenorm = IsDenorm(x);
    __m256d nudged = _mm256_blendv_pd(nudged0, nudged1, isDenorm);

    // Deal with Infinity
    static constexpr double Highest = std::numeric_limits<double>::max();
    nudged = _mm256_blendv_pd(nudged, _mm256_set1_pd(Highest), IsInfinity(x));

    return nudged;
}

} // End namespace hotia