#include "dbl.h"

#include <utility>

#include "../Utility/nudge.h"

namespace hotia
{

namespace intdbl
{

inline std::pair<double, double> TwoSum(double a, double b)
{
	double s = a + b;
	double ap = s - b;
	double bp = s - ap;
	double da = a - ap;
	double db = b - bp;
	double t = da + db;
	return { s, t };
}

inline std::pair<double, double> TwoDiff(double a, double b)
{
	double s = a - b;
	double ap = s + b;
	double bp = s - ap;
	double da = a - ap;
	double db = b + bp;
	double t = da - db;
	return { s, t };
}

Interval add(double a, double b)
{
	auto [res, err] = TwoSum(a, b);
	if (err == 0) return { res, res };
	if (err < 0) return { Prev(res), res };
	return { res, Next(res) };
}

Interval sub(double a, double b)
{
	auto [res, err] = TwoDiff(a, b);
	if (err == 0) return { res, res };
	if (err < 0) return { Prev(res), res };
	return { res, Next(res) };
}

Interval mul(double a, double b)
{
	double res = a * b;
	double err = fma(a, b, -res);
	if (err == 0) return { res, res };
	if (err < 0) return { Prev(res), res };
	return { res, Next(res) };
}

Interval div(double a, double b)
{
	if (!b) return Interval::Empty();
	double res = a / b;
	double err = fma(res, b, -a);
	if (b < 0) err = -err;
	if (err == 0) return { res, res };
	if (err < 0) return { Prev(res), res };
	return { res, Next(res) };
}

Interval plus(double x)
{
	return Interval{ x };
}

Interval minus(double x)
{
	return Interval{ -x };
}

} // End namespace intdbl

} // End namespace hotia