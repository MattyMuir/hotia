// Adapted from https://people.sc.fsu.edu/~jburkardt/cpp_src/toms743/toms743.html
// Barry, D. & Culligan, Patricia & Barry, S.. (1995). Real values of the W-function. ACM Transactions on Mathematical Software. 21. 10.1145/203082.203084. 

#include "lambertw.h"

#include "../Utility/macros.h"
#include "../Utility/domain.h"
#include "../Utility/constants.h"
#include "../Utility/nudge.h"
#include "../Utility/PackPair.h"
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

template <size_t MaxOrder>
static __m256d NearBranchSeries(__m256d p)
{
    // === Constants ===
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
      -0.0000581136075044138168,
      +0.00003907668486743905163539558,
      -0.00002633806474723109873858408,
      +0.00001779034580507958540073628,
      -0.00001204035273955997694227412
    };
    // =================

    // Evaluate polynomial using Horner's Method
    __m256d value = _mm256_fmadd_pd(p, _mm256_set1_pd(q[MaxOrder]), _mm256_set1_pd(q[MaxOrder - 1]));

    for (int64_t i = MaxOrder - 2; i >= 0; i--)
        value = _mm256_fmadd_pd(p, value, _mm256_set1_pd(q[i]));

    return value;
}

static __m256d NearBranchW0(__m256d x)
{
    // Compute p = sqrt(2 e x + 2)
    static constexpr double s2e = 2.331643981597124;
    __m256d p = _mm256_mul_pd(_mm256_sqrt_pd(AddEm(x)), _mm256_set1_pd(s2e));

    return NearBranchSeries<18>(p);
}

static inline __m256d Epi64ToPd(__m256i x)
{
    __m256i perm = _mm256_setr_epi32(0, 2, 4, 6, 0, 0, 0, 0);
    x = _mm256_permutevar8x32_epi32(x, perm);
    return _mm256_cvtepi32_pd(_mm256_castsi256_si128(x));
}

static inline __m256d LogApprox(__m256d x)
{
    static constexpr double ln2 = 0.693147180559945309417232121458;

    __m256i punn = _mm256_castpd_si256(x);
    __m256d exp = Epi64ToPd(_mm256_sub_epi64(_mm256_srli_epi64(punn, 52), _mm256_set1_epi64x(1023)));

    punn = _mm256_and_si256(punn, _mm256_set1_epi64x(0x3FFFFFFFFFFFFFFF));
    punn = _mm256_or_si256(punn, _mm256_set1_epi64x(0x3FF0000000000000));
    __m256d mantissa = _mm256_castsi256_pd(punn);

    __m256d res = _mm256_sub_pd(_mm256_add_pd(exp, mantissa), _mm256_set1_pd(1.0));
    return _mm256_mul_pd(res, _mm256_set1_pd(ln2));
}

__m256d FritschIterations(__m256d x, __m256d value)
{
    // Constants
    static constexpr double c23 = 0.6666666666666666;
    __m256d one = _mm256_set1_pd(1.0);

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

static __m256d GeneralW0(__m256d x)
{
    // === Constants ===
    static constexpr double E = 2.7182818284590452353602874;
    static constexpr double em = 0.36787944117144232160;
    static constexpr double rt2e = 2.3316439815971242034;
    static constexpr double c = 0.29289321881345247560;
    __m256d one = _mm256_set1_pd(1.0);
    // =================

    // First approximation
    __m256d lx = LogApprox(_mm256_add_pd(x, _mm256_set1_pd(E)));
    __m256d approx1 = _mm256_sub_pd(lx, LogApprox(lx));
    approx1 = _mm256_mul_pd(_mm256_div_pd(x, _mm256_add_pd(x, one)), approx1);

    // Second approximation
    __m256d xpem = _mm256_add_pd(x, _mm256_set1_pd(em));
    __m256d reta = _mm256_mul_pd(_mm256_sqrt_pd(xpem), _mm256_set1_pd(rt2e));
    __m256d approx2 = _mm256_fmadd_pd(reta, _mm256_set1_pd(c), _mm256_set1_pd(3.0));
    approx2 = _mm256_add_pd(_mm256_div_pd(reta, approx2), one);
    approx2 = _mm256_sub_pd(_mm256_div_pd(reta, approx2), one);

    // Blend approximations
    __m256d useLarge = _mm256_cmp_pd(x, _mm256_set1_pd(-0.1049), GREATER);
    __m256d value = _mm256_blendv_pd(approx2, approx1, useLarge);

    // Iteration
    return FritschIterations(x, value);
}

static inline __m256d GetErrorsW0(__m256d x)
{
    // Constants
    static constexpr double GeneralError    = 9.436895709313833e-16;
    static constexpr double LargeError = 5.551115123125784e-16;  // x > 150
    static constexpr double NearZeroError   = 3.3306690738754696e-16; // -0.15 < x < 150
    static constexpr double NearBranchError = 1.1102230246251568e-16; // x < -0.36

    // Booleans
    __m256d isLarge = _mm256_cmp_pd(x, _mm256_set1_pd(150), GREATER);
    __m256d isNearZero = _mm256_cmp_pd(x, _mm256_set1_pd(-0.15), GREATER);
    isNearZero = _mm256_andnot_pd(isLarge, isNearZero);
    __m256d nearBranch = _mm256_cmp_pd(x, _mm256_set1_pd(-0.36), LESS);

    // Blend
    __m256d error = _mm256_set1_pd(GeneralError);
    error = _mm256_blendv_pd(error, _mm256_set1_pd(LargeError), isLarge);
    error = _mm256_blendv_pd(error, _mm256_set1_pd(NearZeroError), isNearZero);
    error = _mm256_blendv_pd(error, _mm256_set1_pd(NearBranchError), nearBranch);

    return error;
}

struct LambertW0Simd
{
    PackPair operator()(__m256d x)
    {
        // === Constants ===
        const __m256d infPack = _mm256_set1_pd(std::numeric_limits<double>::infinity());

        // Get masks for values near branch
        __m256d notInf = _mm256_cmp_pd(x, infPack, LESS);
        __m256d isNearBranch = _mm256_cmp_pd(x, _mm256_set1_pd(-0.3556), LESS);
        isNearBranch = _mm256_and_pd(isNearBranch, notInf);
        __m256d isNotNearBranch = _mm256_andnot_pd(isNearBranch, notInf);

        // Compute values
        __m256d values = _mm256_setzero_pd();
        __m256d nbValues = _mm256_setzero_pd();
        if (SIZED_ANY(isNearBranch, 4))
            nbValues = NearBranchW0(x);
        if (SIZED_ANY(isNotNearBranch, 4))
            values = GeneralW0(x);

        // Blend
        __m256d results = _mm256_blendv_pd(values, nbValues, isNearBranch);
        results = _mm256_blendv_pd(infPack, results, notInf);

        return { results, GetErrorsW0(x) };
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
    __m256d infsError, supsError;
    UnaryInterleave2<LambertW0Simd>(&newInfs, &infsError, &newSups, &supsError, x.infs, x.sups, x.intNum);

    // Nudging
    newInfs = MulPrevPZ(infsError, newInfs);
    newSups = MulNextPZ(supsError, newSups);

    // Blend in minus one
    __m256d mOne = _mm256_set1_pd(-1);
    newInfs = _mm256_blendv_pd(mOne, newInfs, defInfs);

    return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
}

static __m256d NearBranchWM1(__m256d x)
{
    static constexpr double s2e = 2.331643981597124;

    // Compute p = -sqrt(2 e x + 2)
    __m256d p = _mm256_mul_pd(_mm256_sqrt_pd(AddEm(x)), _mm256_set1_pd(-s2e));

    return NearBranchSeries<22>(p);
}

static __m256d BetterLogApprox(__m256d x)
{
    // === Constants ===
    __m256d ln2 = _mm256_set1_pd(0.693147180559945309417232121458);
    __m256d c = _mm256_set1_pd(-0.238626940484713889774143051645);
    __m256d one = _mm256_set1_pd(1.0);
    __m256d two = _mm256_set1_pd(2.0);
    // =================

    // Extract exponent
    __m256i punn = _mm256_castpd_si256(x);
    __m256d exp = Epi64ToPd(_mm256_sub_epi64(_mm256_srli_epi64(punn, 52), _mm256_set1_epi64x(1023)));

    // Extract mantissa
    punn = _mm256_and_si256(punn, _mm256_set1_epi64x(0x3FFFFFFFFFFFFFFF));
    punn = _mm256_or_si256(punn, _mm256_set1_epi64x(0x3FF0000000000000));
    __m256d mantissa = _mm256_castsi256_pd(punn);

    // Compute approximation
    __m256d res = _mm256_sub_pd(_mm256_add_pd(exp, mantissa), _mm256_set1_pd(1.0));
    res = _mm256_mul_pd(res, ln2);

    __m256d mSubOne = _mm256_sub_pd(mantissa, one);
    __m256d temp = _mm256_mul_pd(mSubOne, _mm256_sub_pd(mantissa, two));
    res = _mm256_fmadd_pd(temp, c, res);
    return res;
}

__m256d GeneralWM1(__m256d x)
{
    // Constants
    __m256d one = _mm256_set1_pd(1.0);
    __m256d negOne = _mm256_set1_pd(-1.0);
    __m256d c = _mm256_set1_pd(0.3297);
    __m256d tonc = _mm256_set1_pd(-6.0661207158022445);

    // Approximation
    __m256d t = BetterLogApprox(_mm256_sub_pd(_mm256_setzero_pd(), x));
    t = _mm256_sub_pd(negOne, t);

    __m256d approx = _mm256_sqrt_pd(_mm256_mul_pd(t, _mm256_set1_pd(0.5)));
    approx = _mm256_fmadd_pd(approx, c, one);
    approx = _mm256_div_pd(one, approx);
    approx = _mm256_sub_pd(one, approx);
    approx = _mm256_fmsub_pd(approx, tonc, t);
    approx = _mm256_sub_pd(approx, one);

    return FritschIterations(x, approx);
}

static inline __m256d GetErrorsWM1(__m256d x)
{
    // Constants
    static constexpr double GeneralError = 7.771561172376096e-16;
    static constexpr double NearBranchError = 1.1102230246251568e-16; // x < -0.356

    // Booleans
    __m256d nearBranch = _mm256_cmp_pd(x, _mm256_set1_pd(-0.356), LESS);

    // Blend
    __m256d error = _mm256_set1_pd(GeneralError);
    error = _mm256_blendv_pd(error, _mm256_set1_pd(NearBranchError), nearBranch);

    return error;
}

struct LambertWM1Simd
{
    PackPair operator()(__m256d x)
    {
        __m256d isNearBranch = _mm256_cmp_pd(x, _mm256_set1_pd(-0.345), LESS);

        // Compute values
        __m256d values = _mm256_setzero_pd();
        __m256d nbValues = _mm256_setzero_pd();
        if (SIZED_ANY(isNearBranch, 4))
            nbValues = NearBranchWM1(x);
        if (SIZED_ANY(NOT(isNearBranch), 4))
            values = GeneralWM1(x);

        // Blend
        __m256d results = _mm256_blendv_pd(values, nbValues, isNearBranch);

        return { results, GetErrorsWM1(x) };
    }
};

Interval LambertWM1(const Interval& x)
{
    HANDLE_EMPTY(x);

    // Determine properties
    auto [defInfs, defSups] = IntervalOverlaps(x.infs, x.sups, EM_DOWN, 0);
    auto newDef = PackToTrinaries(defInfs, defSups);
    newDef = Trinary::AndArray(newDef, x.def);

    bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);

    // Compute lambert w values
    __m256d infVals, supVals;
    __m256d infsError, supsError;
    UnaryInterleave2<LambertWM1Simd>(&infVals, &infsError, &supVals, &supsError, x.infs, x.sups, x.intNum);

    // Nudging
    __m256d newInfs = MulPrevPZ(supsError, supVals);
    __m256d newSups = MulNextPZ(infsError, infVals);

    // Blend in -inf and -1
    __m256d negInf = _mm256_set1_pd(-std::numeric_limits<double>::infinity());
    __m256d negOne = _mm256_set1_pd(-1);
    __m256d infOverBranch = _mm256_cmp_pd(x.infs, _mm256_set1_pd(EM_DOWN), GREATER);
    __m256d supSubZero = _mm256_cmp_pd(x.sups, _mm256_setzero_pd(), LESS);
    newInfs = _mm256_blendv_pd(negInf, newInfs, supSubZero);
    newSups = _mm256_blendv_pd(negOne, newSups, infOverBranch);

    return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
}

Interval lambertw(const Interval& branch, const Interval& x)
{
    auto branchPoint = branch.GetPoint();
    if (!branchPoint.has_value())
        return Interval::Empty();

    return lambertw(branchPoint.value(), x);
}

Interval lambertw(double branch, const Interval& x)
{
    if (round(branch) != branch)
        return Interval::Empty();

    if (branch == 0.0) return LambertW0(x);
    if (branch == -1.0) return LambertWM1(x);

    return Interval::Empty();
}

} // End namespace hotia