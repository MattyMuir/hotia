#include "exp.h"

#include "../Utility/macros.h"
#include "../Utility/nudge.h"
#include "../Sleef/hotiasleef.h"
#include "../Interleave/interleave.h"

namespace hotia
{

struct ExpSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_expd4_u10avx2(x);
	}
};

Interval exp(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(exp, x);

	__m256d newInfs, newSups;
	UnaryInterleave<ExpSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

	newInfs = Prev(newInfs);
	newSups = Next(newSups);
	return Interval{ newInfs, newSups, x.intNum, x.def, x.allDef, x.allCont };
}

} // End namespace hotia