#include "dbl.h"

#include <MuirLambertW.h>

#include "../Utility/constants.h"
#include "../Utility/nudge.h"

namespace hotia
{

namespace intdbl
{

Interval LambertW0(double x)
{
	if (x < EM_UP)
		return Interval::Empty();

	double res = MuirW0(x);
	return { PrevN<4>(res), NextN<4>(res) };
}

Interval LambertWm1(double x)
{
	if (x < EM_UP || x >= 0)
		return Interval::Empty();

	double res = MuirWm1(x);
	return { PrevN<4>(res), NextN<4>(res) };
}

Interval lambertw(double branch, double x)
{
	if (std::round(branch) != branch)
		return Interval::Empty();

	if (branch == 0)
		return LambertW0(x);
	if (branch == -1)
		return LambertWm1(x);

	return Interval::Empty();
}

} // End namespace intdbl

} // End namespace hotia