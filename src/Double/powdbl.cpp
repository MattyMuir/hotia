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