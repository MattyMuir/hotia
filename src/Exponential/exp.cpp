#include "exp.h"

#define SLEEF_STATIC_LIBS
#include <sleef.h>

#include "../Utility/nudge.h"

namespace hotia
{

Interval exp(const Interval& x)
{
	__m256d newInfs = Prev(Sleef_expd4_u10avx2(x.infs));
	__m256d newSups = Next(Sleef_expd4_u10avx2(x.sups));

	// Prepare return value
	Interval ret;
	ret.infs = newInfs;
	ret.sups = newSups;
	ret.def = x.def;
	ret.cont = x.cont;
	ret.intNum = x.intNum;
	return ret;
}

} // End namespace hotia