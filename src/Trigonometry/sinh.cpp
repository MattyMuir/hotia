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
	DISPATCH_SCALAR(sinh, x);

	__m256d newInfs, newSups;
	UnaryInterleave<SinhSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

	newInfs = PrevN<4>(newInfs);
	newSups = NextN<4>(newSups);
	return Interval{ newInfs, newSups, x.intNum, x.def, x.allDef, x.allCont };
}

} // End namespace hotia