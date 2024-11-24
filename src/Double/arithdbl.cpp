#include "dbl.h"

#include "../Utility/nudge.h"

namespace hotia
{

namespace intdbl
{

Interval add(double a, double b)
{
	double res = a + b;
	return { Prev(res), Next(res) };
}

Interval sub(double a, double b)
{
	double res = a - b;
	return { Prev(res), Next(res) };
}

Interval mul(double a, double b)
{
	double res = a * b;
	return { Prev(res), Next(res) };
}

Interval div(double a, double b)
{
	double res = a / b;
	return { Prev(res), Next(res) };
}

Interval minus(double x)
{
	return -x;
}

} // End namespace intdbl

} // End namespace hotia