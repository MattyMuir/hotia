#include "atan.h"

#include "../Sleef/hotiasleef.h"

#include "../Utility/nudge.h"
#include "../Interleave/interleave.h"

namespace hotia
{

struct AtanSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_atand4_u35avx2(x);
	}
};

Interval atan(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(atan, x);

	__m256d newInfs, newSups;
	UnaryInterleave<AtanSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

	newInfs = PrevN<2>(newInfs);
	newSups = NextN<2>(newSups);
	return { newInfs, newSups, x.intNum, x.def, x.allDef, x.allCont };
}

} // End namespace hotia