#include "tan.h"

#include <numeric>

#include "../Sleef/hotiasleef.h"

#include "../Reduction/reduction.h"
#include "../Utility/extract.h"
#include "../Utility/macros.h"
#include "../Utility/constants.h"
#include "../Utility/nudge.h"
#include "../Interleave/interleave.h"

namespace hotia
{

struct TanSimd
{
	__m256d operator()(__m256d x) const
	{
		static constexpr double LinearThreshold = 2.1491193328908206e-08;
		__m256d y = Sleef_tand4_u35avx2(x);
		__m256d isLinear = _mm256_cmp_pd(Abs(x), _mm256_set1_pd(LinearThreshold), LESS_EQUAL);
		return _mm256_blendv_pd(y, x, isLinear);
	}
};

Interval tan(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(tan, x);

	static constexpr double Infinity = std::numeric_limits<double>::infinity();

	// Find spanning intervals
	__m256d del = _mm256_sub_pd(x.sups, x.infs);
	__m256d spanning = _mm256_cmp_pd(del, _mm256_set1_pd(PI_DOWN), GREATER_EQUAL);

	if (SIZED_ALL(spanning, x.intNum))
		return Interval{ _mm256_set1_pd(-Infinity), _mm256_set1_pd(Infinity), 1, { x.Def() && TF }, false, false };

	// Compute tan of infs and sups
	__m256d infTan, supTan;
	UnaryInterleave<TanSimd>(&infTan, &supTan, x.infs, x.sups, x.intNum);

	// Find spliting intervals
	__m256d splitting = _mm256_cmp_pd(supTan, infTan, LESS);
	splitting = _mm256_andnot_pd(spanning, splitting); // Spanning intervals are not splitting
	uint32_t splitMask = _mm256_movemask_pd(splitting);

	// Check if set is continuous
	uint32_t discontMask = splitMask | _mm256_movemask_pd(spanning);
	discontMask &= (1 << x.intNum) - 1;
	bool allCont = x.allCont && (discontMask == 0);

	__m256d negInfinityPack = _mm256_set1_pd(-Infinity);
	__m256d infinityPack = _mm256_set1_pd(Infinity);

	// Nudging
	infTan = PrevN<4>(infTan);
	supTan = NextN<4>(supTan);

	// Compute newInfs and newSups for non-splitting intervals
	__m256d newInfs[2], newSups[2];
	newInfs[0] = _mm256_blendv_pd(infTan, negInfinityPack, spanning);
	newSups[0] = _mm256_blendv_pd(supTan, infinityPack, _mm256_or_pd(spanning, splitting));

	// Copy over first four properties
	std::array<Trinary, 16> def;
	memcpy(def.data(), x.def.data(), 4);

	// Finish second-half of splitting intervals
	size_t writeIdx = x.intNum;
	for (size_t i = 0; i < x.intNum; i++)
	{
		if (splitMask & 1)
		{
			EXTRACT(newInfs[writeIdx / 4], writeIdx % 4) = -Infinity;
			EXTRACT(newSups[writeIdx / 4], writeIdx % 4) = EXTRACT(supTan, i);
			def[writeIdx] = x.def[i];
			writeIdx++;
		}
		splitMask >>= 1;
	}

	return Reduce(newInfs, newSups, def, x.allDef, allCont, writeIdx);
}

} // End namespace hotia