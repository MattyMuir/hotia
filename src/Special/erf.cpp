#include "erf.h"

#include "../Utility/macros.h"
#include "../Utility/nudge.h"
#include "../Sleef/hotiasleef.h"
#include "../Interleave/interleave.h"

namespace hotia
{

struct ErfSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_erfd4_u10avx2(x);
	}
};

struct ErfcSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_erfcd4_u15avx2(x);
	}
};

Interval erf(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(erf, x);

	__m256d newInfs, newSups;
	UnaryInterleave<ErfSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

	newInfs = Prev(newInfs);
	newSups = Next(newSups);
	return Interval{ newInfs, newSups, x.intNum, x.def, x.allDef, x.allCont };
}

Interval erfc(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(erfc, x);

	__m256d newInfs, newSups;
	UnaryInterleave<ErfcSimd>(&newSups, &newInfs, x.infs, x.sups, x.intNum);

	newInfs = PrevN<2>(newInfs);
	newSups = NextN<2>(newSups);
	return Interval{ newInfs, newSups, x.intNum, x.def, x.allDef, x.allCont };
}

} // End namespace hotia