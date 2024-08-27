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

	__m256d newInfs, newSups;
	UnaryInterleave<TanhSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

	static constexpr double NudgeFactor = 3.885780586188048e-16;
	newInfs = MulPrevPZ(NudgeFactor, newInfs);
	newSups = MulNextPZ(NudgeFactor, newSups);
	return { newInfs, newSups, x.intNum, x.def, x.allDef, x.allCont };
}

} // End namespace hotia