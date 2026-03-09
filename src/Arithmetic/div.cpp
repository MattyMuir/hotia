#include "div.h"

#include "mul.h"
#include "../Utility/nudge.h"

namespace hotia
{

Interval operator/(const Interval& a, const Interval& b)
{
	return div(a, b);
}

Interval operator/(const Interval& a, double d)
{
	return div(a, d);
}

Interval operator/(double d, const Interval& a)
{
	return div(d, a);
}

Interval div(const Interval& a, const Interval& b)
{
	HANDLE_EMPTY2(a, b);
	DISPATCH_SCALAR2(div, a, b);
	return a * Reciprocal(b);
}

Interval div(const Interval& a, double d)
{
	HANDLE_EMPTY(a);
	if (d == 0.0) return Interval::Empty();
	__m256d dPack = _mm256_set1_pd(d);

	__m256d newInfs, newSups;
	if (d < 0)
	{
		newInfs = Prev(_mm256_div_pd(a.sups, dPack));
		newSups = Next(_mm256_div_pd(a.infs, dPack));
	}
	else
	{
		newInfs = Prev(_mm256_div_pd(a.infs, dPack));
		newSups = Next(_mm256_div_pd(a.sups, dPack));
	}

	return Interval{ newInfs, newSups, a.intNum, a.def, a.allDef, a.allCont };
}

Interval div(double d, const Interval& a)
{
	HANDLE_EMPTY(a);
	Interval ret = d * Reciprocal(a);
	ret.infs = Prev(ret.infs);
	ret.sups = Next(ret.sups);
	return ret;
}

} // End namespace hotia