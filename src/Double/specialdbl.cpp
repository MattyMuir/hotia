#include "dbl.h"

#include <numeric>

#include "../Utility/nudge.h"
#include "../Sleef/hotiasleef.h"

namespace hotia
{

namespace intdbl
{

static inline bool IsInt(double x)
{
	return x == std::round(x);
}

Interval abs(double x) { return Interval{ std::abs(x) }; }
Interval sign(double x) { return Interval{ (x == 0) ? 0.0 : ((x < 0) ? -1.0 : 1.0) }; }
Interval round(double x) { return Interval{ std::round(x) }; }
Interval floor(double x) { return Interval{ std::floor(x) }; }
Interval ceil(double x) { return Interval{ std::ceil(x) }; }
Interval trunc(double x) { return Interval{ std::trunc(x) }; }

Interval gamma(double x)
{
	if (IsInt(x) && x <= 0)
		return Interval::Empty();

	double res = Sleef_tgamma_u10(x);
	return { Prev(res), Next(res) };
}

Interval factorial(double x)
{
	return gamma(x + 1);
}

Interval min(double x, double y) { return Interval{ std::min(x, y) }; }
Interval max(double x, double y) { return Interval{ std::max(x, y) }; }

Interval erf(double x)
{
	double res = Sleef_erf_u10(x);
	return { Prev(res), Next(res) };
}

Interval erfc(double x)
{
	double res = Sleef_erfc_u15(x);
	return { PrevN<2>(res), NextN<2>(res) };
}

Interval gcd(double x, double y)
{
	return Interval{ hotia::dbldbl::gcd(x, y) };
}

Interval mod(double x, double y)
{
	if (y == 0) return Interval::Empty();
	double res = fmod(x, y);
	if (x * y < 0) res += y;
	return Interval{ res };
}

} // End namespace intdbl

} // End namespace hotia