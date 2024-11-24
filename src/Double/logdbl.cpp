#include "dbl.h"

#include "../Utility/nudge.h"
#include "../Sleef/hotiasleef.h"

namespace hotia
{

namespace intdbl
{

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

} // End namespace intdbl

} // End namespace hotia