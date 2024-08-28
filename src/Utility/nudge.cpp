#include "nudge.h"

#include <limits>
#include <cstdint>

namespace hotia
{

static constexpr double Inf = std::numeric_limits<double>::infinity();

__m256d Abs(__m256d x)
{
    __m256d signMask = _mm256_castsi256_pd(_mm256_set1_epi64x(0x7fff'ffff'ffff'ffff));
    return _mm256_and_pd(x, signMask);
}

__m256d IsFinite(__m256d x)
{
    __m256d absP = Abs(x);
    __m256d infPack = _mm256_set1_pd(Inf);
    return _mm256_cmp_pd(absP, infPack, NOT_EQUAL);
}

__m256d IsNotFinite(__m256d x)
{
    __m256d absP = Abs(x);
    __m256d infPack = _mm256_set1_pd(Inf);
    return _mm256_cmp_pd(absP, infPack, EQUAL_NAN_TRUE);
}

__m256d IsInfinity(__m256d x)
{
    static constexpr double Infinity = std::numeric_limits<double>::infinity();
    return _mm256_cmp_pd(x, _mm256_set1_pd(Infinity), EQUAL);
}

__m256d IsNegInfinity(__m256d x)
{
    static constexpr double Infinity = std::numeric_limits<double>::infinity();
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

__m256d IsDenormOrZero(__m256d x)
{
    static constexpr double min = std::numeric_limits<double>::min();
    __m256d isDenorm = _mm256_cmp_pd(Abs(x), _mm256_set1_pd(min), LESS);
    return isDenorm;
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

__m256d MulNext(double NudgeFactor, __m256d x)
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
    __m256d nudged1 = Next(x);

    // Blend nudging
    __m256d isDenorm = IsDenormOrZero(x);
    __m256d nudged = _mm256_blendv_pd(nudged0, nudged1, isDenorm);

    // Deal with -Infinity
    static constexpr double Lowest = std::numeric_limits<double>::lowest();
    nudged = _mm256_blendv_pd(nudged, _mm256_set1_pd(Lowest), IsNegInfinity(x));

    return nudged;
}

__m256d MulPrev(double NudgeFactor, __m256d x)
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
    __m256d nudged1 = Prev(x);

    // Blend nudging
    __m256d isDenorm = IsDenormOrZero(x);
    __m256d nudged = _mm256_blendv_pd(nudged0, nudged1, isDenorm);

    // Deal with Infinity
    static constexpr double Highest = std::numeric_limits<double>::max();
    nudged = _mm256_blendv_pd(nudged, _mm256_set1_pd(Highest), IsInfinity(x));

    return nudged;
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