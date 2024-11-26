#include "dbl.h"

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

Interval sqrt(double x)
{
	if (x < 0)
		return Interval::Empty();

	double res = std::sqrt(x);
	return { Prev(res), Next(res) };
}

Interval exp(double x)
{
	double res = Sleef_exp_u10(x);
	return { Prev(res), Next(res) };
}

Interval log(double x)
{
	if (x <= 0)
		return Interval::Empty();

	double res = Sleef_log_u10(x);
	return { Prev(res), Next(res) };
}

Interval log2(double x)
{
	if (x <= 0)
		return Interval::Empty();

	double res = Sleef_log2_u10(x);
	return { Prev(res), Next(res) };
}

Interval log10(double x)
{
	if (x <= 0)
		return Interval::Empty();

	double res = Sleef_log10_u10(x);
	return { Prev(res), Next(res) };
}

Interval log(double b, double x)
{
	if (b == 1.0)
		return Interval::Empty();

	if (b <= 0 || x <= 0)
		return Interval::Empty();

	double lb = Sleef_log_u10(b);
	double lx = Sleef_log_u10(x);

	double lbDown = Prev(lb);
	double lbUp = Next(lb);
	double lxDown = Prev(lx);
	double lxUp = Next(lx);

	double resDown = (b < 1 ? lxUp : lxDown) / (x < 1 ? lbDown : lbUp);
	double resUp = (b < 1 ? lxDown : lxUp) / (x < 1 ? lbUp : lbDown);

	return { Prev(resDown), Next(resUp) };
}

Interval pow(double a, double b)
{
	if (a < 0 && !IsInt(b))
		return Interval::Empty();

	if (a == 0 && b <= 0)
		return Interval::Empty();

	double res = Sleef_pow_u10(a, b);
	return { Prev(res), Next(res) };
}

} // End namespace intdbl

} // End namespace hotia