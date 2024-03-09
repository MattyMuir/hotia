#include "div.h"

#include "mul.h"
#include "../Utility/nudge.h"

namespace hotia
{

Interval operator/(const Interval& a, const Interval& b)
{
	HANDLE_EMPTY2(a, b);
	Interval ret = MulImpl(a, Reciprocal(b, false), true);
	return ret;
}

Interval operator/(const Interval& a, double d)
{
	HANDLE_EMPTY(a);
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

Interval operator/(double d, const Interval& a)
{
	HANDLE_EMPTY(a);
	Interval ret = d * Reciprocal(a, false);
	ret.infs = BigPrev(ret.infs);
	ret.sups = BigNext(ret.sups);
	return ret;
}

} // End namespace hotia