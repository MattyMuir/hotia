#include "asinh.h"

#define SLEEF_STATIC_LIBS
#include <sleef.h>

#include "../Utility/nudge.h"
#include "../Interleave/interleave.h"

namespace hotia
{

struct ASinhSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_asinhd4_u10avx2(x);
	}
};

Interval asinh(const Interval& x)
{
	HANDLE_EMPTY(x);

	__m256d newInfs, newSups;
	UnaryInterleave<ASinhSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

	newInfs = Prev(newInfs);
	newSups = Next(newSups);
	return { newInfs, newSups, x.intNum, x.def, x.allDef, x.allCont };
}

} // End namespace hotia