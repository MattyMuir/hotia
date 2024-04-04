#include "cos.h"

#define SLEEF_STATIC_LIBS
#include <sleef.h>

#include "trigutil.h"
#include "../Utility/macros.h"
#include "../Utility/constants.h"
#include "../Reduction/reduce4.h"
#include "../Utility/nudge.h"
#include "../Interleave/interleave.h"

#define SIN_QUADRANT_0 3
#define SIN_QUADRANT_1 1
#define SIN_QUADRANT_2 0
#define SIN_QUADRANT_3 2

#define QUADRANT_0 SIN_QUADRANT_3
#define QUADRANT_1 SIN_QUADRANT_0
#define QUADRANT_2 SIN_QUADRANT_1
#define QUADRANT_3 SIN_QUADRANT_2

namespace hotia
{

struct SincosSimd
{
	auto operator()(__m256d x) const
	{
		return Sleef_sincosd4_u35avx2(x);
	}
};

Interval cos(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Compute sincos
	__m256d infSin, infCos, supSin, supCos;
	UnaryInterleave2<SincosSimd>(&infSin, &infCos, &supSin, &supCos, x.infs, x.sups, x.intNum);

	// Compute quadrant
	__m256i infQuad = Quadrant(infSin, infCos);
	__m256i supQuad = Quadrant(supSin, supCos);

	// Find spanning intervals
	__m256d del = _mm256_sub_pd(x.sups, x.infs);
	__m256i spanning = DBL_TO_INT(_mm256_cmp_pd(del, _mm256_set1_pd(PI2_DOWN), GREATER_EQUAL));
	__m256i sameQuad = _mm256_cmpeq_epi64(infQuad, supQuad);
	__m256i delAbovePi = DBL_TO_INT(_mm256_cmp_pd(del, _mm256_set1_pd(PI_DOWN), GREATER_EQUAL));
	spanning = _mm256_or_si256(spanning, _mm256_and_si256(sameQuad, delAbovePi));
	spanning = _mm256_or_si256(spanning, DBL_TO_INT(IsNotFinite(x.infs)));
	spanning = _mm256_or_si256(spanning, DBL_TO_INT(IsNotFinite(x.sups)));

	// Find bottom infs
	__m256i bottomInf = IsQuad(supQuad, QUADRANT_0);
	bottomInf = _mm256_or_si256(bottomInf, IsQuad(supQuad, QUADRANT_3));
	bottomInf = _mm256_or_si256(bottomInf, IsQuad(infQuad, QUADRANT_2));
	bottomInf = _mm256_andnot_si256(IsQuad(infQuad, QUADRANT_3), bottomInf);
	bottomInf = _mm256_andnot_si256(sameQuad, bottomInf);
	bottomInf = _mm256_or_si256(bottomInf, spanning);

	// Find top sups
	__m256i topSups = IsQuad(infQuad, QUADRANT_0);
	topSups = _mm256_or_si256(topSups, IsQuad(infQuad, QUADRANT_3));
	topSups = _mm256_or_si256(topSups, IsQuad(supQuad, QUADRANT_1));
	topSups = _mm256_andnot_si256(IsQuad(supQuad, QUADRANT_0), topSups);
	topSups = _mm256_andnot_si256(sameQuad, topSups);
	topSups = _mm256_or_si256(topSups, spanning);

	// Blend into newInfs and newSups
	__m256d newInfs = _mm256_min_pd(infCos, supCos);
	__m256d newSups = _mm256_max_pd(infCos, supCos);

	// Nudging
	static constexpr uint64_t nudgeFactor = std::bit_cast<uint64_t>(3.885780586188048e-16);
	newInfs = MulPrev<nudgeFactor>(newInfs);
	newSups = MulNext<nudgeFactor>(newSups);

	newInfs = _mm256_blendv_pd(newInfs, _mm256_set1_pd(-1.0), INT_TO_DBL(bottomInf));
	newSups = _mm256_blendv_pd(newSups, _mm256_set1_pd(1.0), INT_TO_DBL(topSups));

	return Reduce4(newInfs, newSups, x.def.data(), x.allDef, x.allCont, x.intNum);
}

} // End namespace hotia