#include "dbl.h"

#include "../Utility/nudge.h"
#include "../Sleef/hotiasleef.h"

namespace hotia
{

namespace intdbl
{

Interval sin(double x)
{
	double res = Sleef_sin_u10(x);
	return { Prev(res), Next(res) };
}

Interval cos(double x)
{
	double res = Sleef_cos_u10(x);
	return { Prev(res), Next(res) };
}

Interval tan(double x)
{
	double res = Sleef_tan_u10(x);
	return { Prev(res), Next(res) };
}

Interval asin(double x)
{
	if (x < -1 || x > 1)
		return Interval::Empty();

	double res = Sleef_asin_u10(x);
	return { Prev(res), Next(res) };
}

Interval acos(double x)
{
	if (x < -1 || x > 1)
		return Interval::Empty();

	double res = Sleef_acos_u10(x);
	return { Prev(res), Next(res) };
}

Interval atan(double x)
{
	double res = Sleef_atan_u10(x);
	return { Prev(res), Next(res) };
}

Interval atan2(double x, double y)
{
	if (x == 0 && y == 0) return Interval::Empty();
	double res = Sleef_atan2_u10(x, y);
	return { Prev(res), Next(res) };
}

Interval sinh(double x)
{
	double res = Sleef_sinh_u10(x);
	return { Prev(res), Next(res) };
}
Interval cosh(double x)
{
	double res = Sleef_cosh_u10(x);
	return { Prev(res), Next(res) };
}

Interval tanh(double x)
{
	double res = Sleef_tanh_u10(x);
	return { Prev(res), Next(res) };
}

Interval asinh(double x)
{
	double res = Sleef_asinh_u10(x);
	return { Prev(res), Next(res) };
}

Interval acosh(double x)
{
	if (x < 1)
		return Interval::Empty();

	double res = Sleef_acosh_u10(x);
	return { Prev(res), Next(res) };
}

Interval atanh(double x)
{
	if (x <= -1 || x >= 1)
		return Interval::Empty();

	double res = Sleef_atanh_u10(x);
	return { Prev(res), Next(res) };
}

} // End namespace intdbl

} // End namespace hotia