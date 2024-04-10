#include "log.h"

#include <array>
#include <bit>
#include <limits>

#define SLEEF_STATIC_LIBS
#include <sleef.h>

#include "../Utility/extract.h"
#include "../Utility/macros.h"
#include "../Utility/nudge.h"
#include "../Utility/domain.h"
#include "../Interleave/interleave.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

struct LogSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_logd4_u35avx2(x);
	}
};

Interval LogImpl(const Interval& x, bool nudge)
{
	HANDLE_EMPTY(x);

	// Determine properties
	auto [defInfs, defSups] = IntervalAbove(x.infs, x.sups, 0.0);
	auto newDef = PackToTrinaries(defInfs, defSups);
	newDef = Trinary::AndArray(newDef, x.def);

	bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);

	// Compute logs
	__m256d newInfs, newSups;
	UnaryInterleave<LogSimd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

	// Nudging
	if (nudge)
	{
		static constexpr uint64_t nudgeFactor = std::bit_cast<uint64_t>(3.885780586188048e-16);
		newInfs = MulPrev<nudgeFactor>(newInfs);
		newSups = MulNext<nudgeFactor>(newSups);
	}

	// Blend in x = 0
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d x0Val = _mm256_set1_pd(-Infinity);
	newInfs = _mm256_blendv_pd(x0Val, newInfs, defInfs);
	
	return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
}

Interval log(const Interval& x)
{
	return LogImpl(x, true);
}

} // End namespace hotia