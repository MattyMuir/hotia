#include "Interval.h"

#include <cassert>

#include "helpers.h"

namespace hotia
{
Interval::Interval(double x)
	: infs(x, 0, 0, 0), sups(x, 0, 0, 0) {}

Interval::Interval(double inf, double sup)
	: infs(inf, 0, 0, 0), sups(sup, 0, 0, 0)
{
#ifdef _DEBUG
	assert(inf <= sup);
#endif
}

Interval Interval::operator+(Interval i)
{
	if (intNum == 1 && i.intNum == 1)
	{
		double inf = prev(infs[0] + i.infs[0]);
		double sup = next(sups[0] + i.sups[0]);

		ThreeValuedBool def = CombineDefined(defined[0], i.defined[0]);
		ThreeValuedBool cont{ continuous[0].inf && i.continuous[0].inf, true };
		return Interval{ inf, sup, def, cont };
	}
	else
	{
		return 0.0;
	}
}
Interval::Interval(double inf, double sup, ThreeValuedBool def, ThreeValuedBool cont)
	: infs(inf, 0, 0, 0), sups(sup, 0, 0, 0),
	defined{ def, true, true, true }, continuous{ cont, true, true, true } {}

ThreeValuedBool Interval::CombineDefined(ThreeValuedBool dom1, ThreeValuedBool dom2)
{
	return { dom1.inf && dom2.inf, dom1.sup && dom2.sup };
}
}