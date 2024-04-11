#include "acos.h"

#define SLEEF_STATIC_LIBS
#include <sleef.h>

#include "../Utility/macros.h"
#include "../Utility/nudge.h"
#include "../Utility/domain.h"
#include "../Utility/constants.h"
#include "../Interleave/interleave.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

struct AcosSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_acosd4_u35avx2(x);
	}
};

Interval acos(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Determine properties
	auto [defInfs, defSups] = IntervalOverlaps(x.infs, x.sups, -1.0, 1.0);
	auto newDef = PackToTrinaries(defInfs, defSups);
	newDef = Trinary::AndArray(newDef, x.def);

	bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);

	// Compute asins
	__m256d newInfs, newSups;
	UnaryInterleave<AcosSimd>(&newSups, &newInfs, x.infs, x.sups, x.intNum);

	// Nudging
	static constexpr uint64_t nudgeFactor = std::bit_cast<uint64_t>(3.885780586188048e-16);
	newInfs = MulPrev<nudgeFactor>(newInfs);
	newSups = MulNext<nudgeFactor>(newSups);

	// Blend in 0 and pi
	__m256d zero = _mm256_setzero_pd();
	__m256d pi = _mm256_set1_pd(PI_UP);
	__m256d infOverNegOne = _mm256_cmp_pd(x.infs, _mm256_set1_pd(-1.0), GREATER);
	__m256d supSubOne = _mm256_cmp_pd(x.sups, _mm256_set1_pd(1.0), LESS);
	newInfs = _mm256_blendv_pd(zero, newInfs, supSubOne);
	newSups = _mm256_blendv_pd(pi, newSups, infOverNegOne);

	return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
}

} // End namespace hotia