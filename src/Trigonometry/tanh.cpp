#include "tanh.h"

#include "../Sleef/hotiasleef.h"

#include "../Utility/nudge.h"
#include "../Interleave/interleave.h"

namespace hotia
{

struct TanhSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_tanhd4_u35avx2(x);
	}
};

Interval tanh(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(tanh, x);

	__m256d newInfs, newSups;
	UnaryInterleave<TanhSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

	newInfs = PrevN<3>(newInfs);
	newSups = NextN<3>(newSups);
	return { newInfs, newSups, x.intNum, x.def, x.allDef, x.allCont };
}

} // End namespace hotia