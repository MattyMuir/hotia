#include "lambertwserial.h"

#include <cstdint>
#include <limits>
#include <bit>

#include "../Utility/constants.h"

namespace hotia
{

static constexpr double Infinity = std::numeric_limits<double>::infinity();
static constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

struct Int128
{
    uint64_t low, high;
};

static inline uint64_t Mantissa(double x)
{
    uint64_t punn = std::bit_cast<uint64_t>(x);
    return (punn & 0xfffffffffffff) | (1ULL << 52);
}

double AddEm(double x)
{
    // Constants
    static constexpr uint64_t emLow = 0xc6aeb7b1e0a4153e;
    static constexpr uint64_t emHigh = 0x00178b56362cef37;

    // Subtract
    Int128 fullMan{ emLow, emHigh - Mantissa(x) };

    // Get shift amount
    uint64_t shamt = std::countl_zero(fullMan.high) - 11;

    // Shift
    uint64_t newMan = fullMan.high << shamt;
    newMan |= fullMan.low >> (64 - shamt);

    // New exponent
    uint64_t negExp = shamt + 2;
    uint64_t biasedExp = 1023 - negExp;

    uint64_t result = (newMan & 0xfffffffffffff) | (biasedExp << 52);

    return std::bit_cast<double>(result);
}

double LogApprox(double x)
{
    // Constants
    static constexpr double ln2 = 0.693147180559945309417232121458;

    uint64_t punn = std::bit_cast<uint64_t>(x);
    int64_t exp = (int64_t)(punn >> 52) - 1023;
    double mantissa = std::bit_cast<double>((punn & 0x3FFFFFFFFFFFFFFF) | 0x3FF0000000000000);

    return (mantissa + exp - 1) * ln2;
}

double BetterLogApprox(double x)
{
    // Constants
    static constexpr double ln2 = 0.693147180559945309417232121458;
    static constexpr double c = -0.238626940484713889774143051645;

    uint64_t punn = std::bit_cast<uint64_t>(x);
    int64_t exp = (int64_t)(punn >> 52) - 1023;
    double mantissa = std::bit_cast<double>((punn & 0x3FFFFFFFFFFFFFFF) | 0x3FF0000000000000);

    // Compute approximation
    double res = (mantissa + exp - 1) * ln2;
    double mSubOne = mantissa - 1;
    double temp = mSubOne * (mantissa - 2);
    res = temp * c + res;
    return res;
}

double FritschIterations(double x, double value)
{
    // Constants
    static constexpr double c23 = 0.6666666666666666;

    for (size_t i = 0; i < 2; i++)
    {
        double xov = (x == value) ? 1 : x / value;
        double zn = log(xov) - value;
        double temp = 1.0 + value;
        double temp2 = temp + c23 * zn;
        temp2 = 2.0 * temp * temp2;
        value = value * (1.0 + (zn / temp) * (temp2 - zn) / (temp2 - 2.0 * zn));
    }

    return value;
}

template <size_t MaxOrder>
static double NearBranchSeries(double p)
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
    double value = p * q[MaxOrder] + q[MaxOrder - 1];

    for (int64_t i = MaxOrder - 2; i >= 0; i--)
        value = p * value + q[i];

    return value;
}

double GeneralW0(double x)
{
    // === Constants ===
    static constexpr double E = 2.7182818284590452353602874;
    static constexpr double em = 0.36787944117144232160;
    static constexpr double rt2e = 2.3316439815971242034;
    static constexpr double c = 0.29289321881345247560;
    // =================

    // Approximations
    double approx;
    if (x > -0.1049)
    {
        // First approximation
        double lx = LogApprox(x + E);
        double approx1 = lx - LogApprox(lx);
        approx1 *= x / (x + 1);
        approx = approx1;
    }
    else
    {
        // Second approximation
        double xpem = x + em;
        double reta = sqrt(xpem) * rt2e;
        double approx2 = reta * c + 3;
        approx2 = (reta / approx2) + 1;
        approx2 = (reta / approx2) - 1;
        approx = approx2;
    }

    return FritschIterations(x, approx);
}

double NearBranchW0(double x)
{
    // Compute p = sqrt(2 e x + 2)
    static constexpr double s2e = 2.331643981597124;
    double p = sqrt(AddEm(x)) * s2e;

    return NearBranchSeries<18>(p);
}

double LambertW0(double x)
{
    if (x <= EM_DOWN)
        return NaN;

    if (x == Infinity)
        return Infinity;

    if (x < -0.3556)
        return NearBranchW0(x);

    return GeneralW0(x);
}

double GeneralWM1(double x)
{
    // Constants
    static constexpr double c = 0.3297;
    static constexpr double tonc = -6.0661207158022445;

    // Approximation
    double t = BetterLogApprox(-x);
    t = -1 - t;

    double approx = sqrt(t * 0.5);
    approx = approx * c + 1;
    approx = 1.0 / approx;
    approx = 1 - approx;
    approx = approx * tonc - t;
    approx = approx - 1.0;

    return FritschIterations(x, approx);
}

double NearBranchWM1(double x)
{
    // Compute p = -sqrt(2 e x + 2)
    static constexpr double s2e = 2.331643981597124;
    double p = -sqrt(AddEm(x)) * s2e;

    return NearBranchSeries<22>(p);
}

double LambertWM1(double x)
{
    if (x <= EM_DOWN || x >= 0)
        return NaN;

    if (x < -0.345)
        return NearBranchWM1(x);

    return GeneralWM1(x);
}

double lambertw(double branch, double x)
{
    if (round(branch) != branch)
        return NaN;

    if (branch == 0)
        return LambertW0(x);
    if (branch == -1)
        return LambertWM1(x);

    return NaN;
}

} // End namespace hotia