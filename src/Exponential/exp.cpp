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
	return { newInfs, newSups, x.intNum, x.def, x.cont };
}

} // End namespace hotia