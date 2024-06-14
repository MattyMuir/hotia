// Adapted from https://people.sc.fsu.edu/~jburkardt/cpp_src/toms743/toms743.html
// Barry, D. & Culligan, Patricia & Barry, S.. (1995). Real values of the W-function. ACM Transactions on Mathematical Software. 21. 10.1145/203082.203084. 

#include "lambertw.h"

#include "../Utility/macros.h"
#include "../Utility/domain.h"
#include "../Utility/constants.h"
#include "../Utility/nudge.h"
#include "../Interleave/interleave.h"
#include "../Reduction/reduce4.h"
#include "../Sleef/hotiasleef.h"

// TODO - remove
#include <iostream>

namespace hotia
{

static inline __m256i Lzcnt(__m256i a)
{
    uint64_t c0 = std::countl_zero((uint64_t)_mm256_extract_epi64(a, 0));
    uint64_t c1 = std::countl_zero((uint64_t)_mm256_extract_epi64(a, 1));
    uint64_t c2 = std::countl_zero((uint64_t)_mm256_extract_epi64(a, 2));
    uint64_t c3 = std::countl_zero((uint64_t)_mm256_extract_epi64(a, 3));

    return _mm256_setr_epi64x(c0, c1, c2, c3);
}

static inline __m256i Mantissa(__m256d x)
{
    static constexpr uint64_t MantissaMask = 0xfffffffffffff;
    static constexpr uint64_t ImpliedOne = (1ULL << 52);

    __m256i punn = _mm256_castpd_si256(x);
    punn = _mm256_and_si256(punn, _mm256_set1_epi64x(MantissaMask));
    punn = _mm256_or_si256(punn, _mm256_set1_epi64x(ImpliedOne));

    return punn;
}

static inline __m256d AddEm(__m256d x)
{
    // Constants
    static constexpr uint64_t emLow = 0xc6aeb7b1e0a4153e;
    static constexpr uint64_t emHigh = 0x00178b56362cef37;

    // Subtract mantissas
    __m256i fullLow = _mm256_set1_epi64x(emLow);
    __m256i fullHigh = _mm256_sub_epi64(_mm256_set1_epi64x(emHigh), Mantissa(x));

    // Get shift amount
    __m256i shamt = _mm256_sub_epi64(Lzcnt(fullHigh), _mm256_set1_epi64x(11));

    // Perform shift
    __m256i newMan = _mm256_sllv_epi64(fullHigh, shamt);
    __m256i oppShamt = _mm256_sub_epi64(_mm256_set1_epi64x(64), shamt);
    newMan = _mm256_or_si256(newMan, _mm256_srlv_epi64(fullLow, oppShamt));

    // New exponent
    __m256i biasedExp = _mm256_sub_epi64(_mm256_set1_epi64x(1021), shamt);

    // Combine mantissa and exponent
    __m256i result = _mm256_and_si256(newMan, _mm256_set1_epi64x(0xfffffffffffff));
    result = _mm256_or_si256(result, _mm256_slli_epi64(biasedExp, 52));

    return _mm256_castsi256_pd(result);
}

static __m256d NearBranchW0(__m256d x)
{
    // === Constants ===
    static constexpr double s2e = 2.331643981597124;
    static constexpr double q[] = {
      -1,
      +1,
      -0.333333333333333333,
      +0.152777777777777778,
      -0.0796296296296296296,
      +0.0445023148148148148,
      -0.0259847148736037625,
      +0.0156356325323339212,
      -0.00961689202429943171,
      +0.00601454325295611786,
      -0.00381129803489199923,
      +0.00244087799114398267,
      -0.00157693034468678425,
      +0.00102626332050760715,
      -0.000672061631156136204,
      +0.000442473061814620910,
      -0.000292677224729627445,
      +0.000194387276054539318,
      -0.000129574266852748819,
      +0.0000866503580520812717,
      -0.0000581136075044138168
    };
    // =================

    // Compute p = sqrt(2 e x + 2)
    __m256d p = _mm256_mul_pd(_mm256_sqrt_pd(AddEm(x)), _mm256_set1_pd(s2e));

    // Evaluate polynomial using Horner's Method
    __m256d value = _mm256_fmadd_pd(p, _mm256_set1_pd(q[20]), _mm256_set1_pd(q[19]));

    for (int64_t i = 18; i >= 0; i--)
        value = _mm256_fmadd_pd(p, value, _mm256_set1_pd(q[i]));

    return value;
}

static __m256d GeneralW0(__m256d x)
{
    // === Constants ===
    static constexpr double c23 = 0.6666666666666666;
    static constexpr double E = 2.7182818284590452353602874;
    // =================

    __m256d one = _mm256_set1_pd(1.0);
    __m256d zero = _mm256_setzero_pd();

    // First approximation
    __m256d rxp = _mm256_div_pd(one, _mm256_add_pd(x, one));
    __m256d lx = Sleef_logd4_u35avx2(_mm256_add_pd(x, _mm256_mul_pd(rxp, _mm256_set1_pd(3.0))));
    __m256d llx = Sleef_logd4_u35avx2(lx);
    __m256d approx1 = _mm256_mul_pd(_mm256_mul_pd(_mm256_sub_pd(lx, llx), x), rxp);

    // Second approximation
    __m256d ex = _mm256_mul_pd(x, _mm256_set1_pd(E));
    __m256d approx2 = _mm256_mul_pd(_mm256_sqrt_pd(_mm256_add_pd(ex, one)), _mm256_set1_pd(1.13));
    approx2 = _mm256_sub_pd(approx2, one);

    // Interpolate
    __m256d ler = _mm256_max_pd(_mm256_sub_pd(zero, ex), zero);
    ler = _mm256_mul_pd(ler, ler);

    approx1 = _mm256_mul_pd(approx1, _mm256_sub_pd(one, ler));
    approx2 = _mm256_mul_pd(approx2, ler);

    __m256d value = _mm256_add_pd(approx1, approx2);

    // Iteration
    for (size_t i = 0; i < 2; i++)
    {
        __m256d xov = _mm256_div_pd(x, value);

        // If values are equal, division is one
        __m256d valsEq = _mm256_cmp_pd(x, value, EQUAL);
        xov = _mm256_blendv_pd(xov, one, valsEq);
        
        __m256d zn = _mm256_sub_pd(Sleef_logd4_u35avx2(xov), value);
        __m256d temp = _mm256_add_pd(value, one);
        __m256d temp2 = _mm256_fmadd_pd(zn, _mm256_set1_pd(c23), temp);

        temp2 = _mm256_mul_pd(temp, temp2);
        temp2 = _mm256_add_pd(temp2, temp2);

        __m256d temp3 = _mm256_sub_pd(temp2, _mm256_add_pd(zn, zn));
        __m256d temp4 = _mm256_mul_pd(_mm256_div_pd(zn, temp), _mm256_sub_pd(temp2, zn));
        value = _mm256_mul_pd(value, _mm256_add_pd(_mm256_div_pd(temp4, temp3), one));
    }

    return value;
}

struct LambertW0Simd
{
    __m256d operator()(__m256d x)
    {
        __m256d values, nbValues;

        __m256d isNearBranch = _mm256_cmp_pd(x, _mm256_set1_pd(-0.36), LESS);
        if (SIZED_ANY(isNearBranch, 4))
            nbValues = NearBranchW0(x);
        if (SIZED_ANY(NOT(isNearBranch), 4))
            values = GeneralW0(x);

        return _mm256_blendv_pd(values, nbValues, isNearBranch);
    }
};

Interval LambertW0(const Interval& x)
{
    HANDLE_EMPTY(x);

    // Determine properties
    auto [defInfs, defSups] = IntervalAbove(x.infs, x.sups, EM_DOWN);
    auto newDef = PackToTrinaries(defInfs, defSups);
    newDef = Trinary::AndArray(newDef, x.def);

    bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);

    // Compute lambert w values
    __m256d newInfs, newSups;
    UnaryInterleave<LambertW0Simd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

    // Nudging - TODO
    newInfs = MulPrevPZ(8e-16, newInfs);
    newSups = MulNextPZ(8e-16, newSups);

    // Blend in minus one
    __m256d mOne = _mm256_set1_pd(-1);
    newInfs = _mm256_blendv_pd(mOne, newInfs, defInfs);

    return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
}

Interval LambertWM1(const Interval& x)
{
    HANDLE_EMPTY(x);
}

Interval lambertw(int64_t branch, const Interval& x)
{
    if (branch == 0)
        return LambertW0(x);
    else if (branch == -1)
        return LambertWM1(x);
    else
        return Interval::Empty();
}

} // End namespace hotia