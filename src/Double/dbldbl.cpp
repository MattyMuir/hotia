#include "dbl.h"

#include <numeric>

#include <MuirLambertW.h>

namespace hotia
{

namespace dbldbl
{

double add(double a, double b) { return a + b; }
double sub(double a, double b) { return a - b; }
double mul(double a, double b) { return a * b; }
double div(double a, double b) { return a / b; }
double plus(double x) { return x; }
double minus(double x) { return -x; }

double sin(double x) { return std::sin(x); }
double cos(double x) { return std::cos(x); }
double tan(double x) { return std::tan(x); }
double asin(double x) { return std::asin(x); }
double acos(double x) { return std::acos(x); }
double atan(double x) { return std::atan(x); }
double atan2(double x, double y) { return std::atan2(x, y); }
double sinh(double x) { return std::sinh(x); }
double cosh(double x) { return std::cosh(x); }
double tanh(double x) { return std::tanh(x); }
double asinh(double x) { return std::asinh(x); }
double acosh(double x) { return std::acosh(x); }
double atanh(double x) { return std::atanh(x); }

double sqrt(double x) { return std::sqrt(x); }
double exp(double x) { return std::exp(x); }
double log(double x) { return std::log(x); }
double log2(double x) { return std::log2(x); }
double log10(double x) { return std::log10(x); }
double log(double b, double x) { return std::log(x) / std::log(b); }
double pow(double a, double b) { return std::pow(a, b); }
double LambertW0(double x) { return MuirW0(x); }
double LambertWm1(double x) { return MuirWm1(x); }
double lambertw(double branch, double x)
{
	if (round(branch) != branch)
		return NaN;

	if (branch == 0)
		return MuirW0(x);
	if (branch == -1)
		return MuirWm1(x);

	return NaN;
}

double abs(double x) { return std::abs(x); }
double sign(double x) { return (x == 0) ? 0.0 : ((x < 0) ? -1.0 : 1.0); }
double round(double x) { return std::round(x); }
double floor(double x) { return std::floor(x); }
double ceil(double x) { return std::ceil(x); }
double trunc(double x) { return std::trunc(x); }
double gamma(double x) { return std::tgamma(x); }
double factorial(double x) { return std::tgamma(x + 1); }
double min(double x, double y) { return std::min(x, y); }
double max(double x, double y) { return std::max(x, y); }
double erf(double x) { return std::erf(x); }
double erfc(double x) { return std::erfc(x); }

static inline std::pair<uint64_t, uint64_t> CountTwos(double x)
{
	uint64_t punn = std::bit_cast<uint64_t>(x);
	uint64_t mantissa = (punn & 0xfffffffffffff) | 0x10000000000000;
	int64_t e = (int64_t)(punn >> 52) - 1075;
	int64_t ed = std::countr_zero(mantissa);
	return { mantissa >> ed, e + ed };
}

double gcd(double x, double y)
{
	x = abs(round(x));
	y = abs(round(y));

	// Check if x and y can be safely converted to ints
	static constexpr double MaxValue = (double)UINT64_MAX;
	if (x < MaxValue && y < MaxValue)
		return (double)std::gcd((uint64_t)x, (uint64_t)y);

	// If not, extract powers of 2
	auto [xr, xn] = CountTwos(x);
	auto [yr, yn] = CountTwos(y);
	return ldexp((double)std::gcd(xr, yr), std::min(xn, yn));
}

double mod(double x, double y)
{
	if (y == 0) return NAN;
	double res = fmod(x, y);
	if ((res < 0 && y > 0) || (res > 0 && y < 0)) res += y;
	return res;
}

} // End namespace dbldbl

} // End namespace hotia