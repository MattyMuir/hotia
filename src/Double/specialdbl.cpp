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

Interval abs(double x) { return std::abs(x); }
Interval sign(double x) { return (x == 0) ? 0.0 : ((x < 0) ? -1.0 : 1.0); }
Interval round(double x) { return std::round(x); }
Interval floor(double x) { return std::floor(x); }
Interval ceil(double x) { return std::ceil(x); }
Interval trunc(double x) { return std::trunc(x); }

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

Interval min(double x, double y) { return std::min(x, y); }
Interval max(double x, double y) { return std::max(x, y); }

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
	return hotia::dbldbl::gcd(x, y);
}

Interval mod(double x, double y)
{
	if (y == 0) return Interval::Empty();
	double res = fmod(x, y);
	if (x * y < 0) res += y;
	return { PrevN<2>(res), NextN<2>(res) }; // TODO: verify nudge amount
}

} // End namespace intdbl

} // End namespace hotia