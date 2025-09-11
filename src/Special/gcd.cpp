#include "gcd.h"

#include <numeric>

#include "../Utility/macros.h"
#include "../Utility/extract.h"
#include "../Reduction/prereduction.h"
#include "../Reduction/reduction.h"
#include "../Reduction/reduce4.h"
#include "../Double/dbl.h"

namespace hotia
{

Interval gcd(double a, const Interval& b)
{
	return gcd(Interval{ a }, b);
}

Interval gcd(const Interval& a, double b)
{
	return gcd(a, Interval{ b });
}

Interval gcd(const Interval& a, const Interval& b)
{
	HANDLE_EMPTY2(a, b);
	//DISPATCH_SCALAR2(gcd, a, b);

	// Pre reduction
	Interval newA{ a };
	Interval newB{ b };
	PreReduction(newA, newB);

	// Storage for results
	double newInfsMem[16], newSupsMem[16];
	std::array<Trinary, 16> newDef;
	bool newAllCont = newA.allCont && newB.allCont;

	bool hasLazy = false;
	double lazyMin = DBL_MAX, lazyMax = -DBL_MAX;
	Trinary lazyDef = AndOrInvariant;
	size_t writeIdx = 0;
	for (size_t aIdx = 0; aIdx < newA.intNum; aIdx++)
	{
		for (size_t bIdx = 0; bIdx < newB.intNum; bIdx++)
		{
			// Extract endpoints
			double aInf = round(EXTRACT(newA.infs, aIdx));
			double aSup = round(EXTRACT(newA.sups, aIdx));
			double bInf = round(EXTRACT(newB.infs, bIdx));
			double bSup = round(EXTRACT(newB.sups, bIdx));
			
			// Property handling
			Trinary aDef = newA.def[aIdx];
			Trinary bDef = newB.def[bIdx];
			newAllCont &= (aInf == aSup) && (bInf == bSup);

			// Determine laziness
			double lazyThreshold = ::floor(16.0 / (newA.intNum * newB.intNum));
			bool isLazy = ((aSup - aInf + 1) * (bSup - bInf + 1) > lazyThreshold);
			hasLazy |= isLazy;

			// Handle lazy intervals
			if (isLazy)
			{
				double newLazyMin = (aInf <= 0 && aSup >= 0 && bInf <= 0 && bSup >= 0) ? 0.0 : 1.0;
				lazyMin = std::min(lazyMin, newLazyMin);

				double infMax = std::max(::abs(aInf), ::abs(bInf));
				double supMax = std::max(::abs(aSup), ::abs(bSup));
				double newLazyMax = std::max(infMax, supMax);
				lazyMax = std::max(lazyMax, newLazyMax);

				lazyDef = Trinary::AndOr(lazyDef, aDef && bDef);
				continue;
			}

			// Handle non-lazy intervals
			uint64_t aWidth = aSup - aInf;
			uint64_t bWidth = bSup - bInf;
			for (uint64_t aIdx = 0; aIdx <= aWidth; aIdx++)
			{
				for (uint64_t bIdx = 0; bIdx <= bWidth; bIdx++)
				{
					double ai = aInf + aIdx;
					double bi = bInf + bIdx;
					double gcd = hotia::dbldbl::gcd(ai, bi);
					newInfsMem[writeIdx] = gcd;
					newSupsMem[writeIdx] = gcd;
					newDef[writeIdx] = aDef && bDef;
					writeIdx++;
				}
			}
		}
	}

	// Add lazy intervals
	if (hasLazy)
	{
		newInfsMem[writeIdx] = lazyMin;
		newSupsMem[writeIdx] = lazyMax;
		newDef[writeIdx] = lazyDef;
		writeIdx++;
	}

	// Load to packs
	__m256d newInfs[4], newSups[4];
	for (size_t i = 0; i < 4; i++)
	{
		newInfs[i] = _mm256_loadu_pd(newInfsMem + i * 4);
		newSups[i] = _mm256_loadu_pd(newSupsMem + i * 4);
	}

	return Reduce(newInfs, newSups, newDef, a.allDef && b.allDef, newAllCont, writeIdx);
}

} // End namespace hotia