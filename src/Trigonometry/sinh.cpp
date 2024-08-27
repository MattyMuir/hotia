#include "sinh.h"

#include "../Sleef/hotiasleef.h"

#include "../Utility/nudge.h"
#include "../Interleave/interleave.h"

namespace hotia
{

struct SinhSimd
{
	__m256d operator()(__m256d x) const
	{
		static constexpr double LinearThreshold = 3.411514289836084e-08;
		__m256d y = Sleef_sinhd4_u35avx2(x);
		__m256d isLinear = _mm256_cmp_pd(Abs(x), _mm256_set1_pd(LinearThreshold), LESS_EQUAL);
		return _mm256_blendv_pd(y, x, isLinear);
	}
};

Interval sinh(const Interval& x)
{
	HANDLE_EMPTY(x);

	__m256d newInfs, newSups;
	UnaryInterleave<SinhSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

	static constexpr double NudgeFactor = 3.885780586188048e-16;
	newInfs = MulPrevPZ(NudgeFactor, newInfs);
	newSups = MulNextPZ(NudgeFactor, newSups);
	return Interval{ newInfs, newSups, x.intNum, x.def, x.allDef, x.allCont };
}

} // End namespace hotia