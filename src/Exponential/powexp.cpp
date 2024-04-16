#include "powexp.h"

#define SLEEF_STATIC_LIBS
#include <sleef.h>

#include "../Utility/macros.h"
#include "../Utility/domain.h"
#include "../Utility/nudge.h"
#include "../Interleave/interleave.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

class PowExpSimd
{
public:
	PowExpSimd(double base_)
		: base(_mm256_set1_pd(base_)) {}

	__m256d operator()(__m256d x) const
	{
		return Sleef_powd4_u10avx2(base, x);
	}

protected:
	__m256d base;
};

Interval NegPowExp(double x, const Interval& y)
{
	HANDLE_EMPTY(y);
}

Interval ZeroPowExp(const Interval& y)
{
	HANDLE_EMPTY(y);

	// Property tracking
	auto [defInfs, defSups] = IntervalAbove(y.infs, y.sups, 0.0);

	Trinary domain{ SIZED_ALL(defInfs, y.intNum), SIZED_ANY(defSups, y.intNum) };
	if (!domain.Sup()) return Interval::Empty();
	Trinary newDef = y.Def() && domain;
	bool newAllDef = y.allDef && newDef.Inf();

	// Return
	__m256d zero = _mm256_setzero_pd();
	return Interval{ zero, zero, 1, { newDef, F, F, F }, newAllDef, y.allCont };
}

Interval PosPowExp(double x, const Interval& y)
{
	HANDLE_EMPTY(y);

	// Compute exponentials
	__m256d newInfs, newSups;
	UnaryInterleave(PowExpSimd{ x }, &newInfs, &newSups, y.infs, y.sups, y.intNum);

	// Nudging
	newInfs = Prev(newInfs);
	newSups = Next(newSups);

	return Reduce4(newInfs, newSups, y.def.data(), y.allDef, y.allCont, y.intNum);
}

Interval pow(double x, const Interval& y)
{
	if (x < 0.0) return NegPowExp(x, y);
	if (x == 0.0) return ZeroPowExp(y);
	return PosPowExp(x, y);
}

} // End namespace hotia