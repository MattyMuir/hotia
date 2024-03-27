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

__m256d Next(__m256d x)
{
    __m256i one = _mm256_set1_epi64x(1);

    // Prepare increment
    __m256d isNegative = _mm256_cmp_pd(x, _mm256_setzero_pd(), LESS);
    __m256i incr = _mm256_or_si256(one, DBL_TO_INT(isNegative));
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
    __m256d isPositive = _mm256_cmp_pd(x, _mm256_setzero_pd(), GREATER);
    __m256i incr = _mm256_or_si256(one, DBL_TO_INT(isPositive));
    incr = _mm256_andnot_si256(DBL_TO_INT(IsNegInfinity(x)), incr);

    // Sign flip for 0.0
    __m256i zero = _mm256_setzero_si256();
    __m256i isZero = _mm256_cmpeq_epi64(DBL_TO_INT(x), zero);
    __m256i signFlip = _mm256_slli_epi64(isZero, 63);
    x = _mm256_xor_pd(x, INT_TO_DBL(signFlip));

    return INT_TO_DBL(_mm256_add_epi64(DBL_TO_INT(x), incr));
}

__m256d BigNext(__m256d x)
{
    __m256d nudged = Next(x);
    constexpr uint64_t nudgeFactor = std::bit_cast<uint64_t>(3.331e-16);
    return MulNext<nudgeFactor>(nudged);
}

__m256d BigPrev(__m256d x)
{
    __m256d nudged = Prev(x);
    constexpr uint64_t nudgeFactor = std::bit_cast<uint64_t>(3.331e-16);
    return MulPrev<nudgeFactor>(nudged);
}

} // End namespace hotia