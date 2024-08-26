#include "equal.h"

#include <unordered_set>

#include "../Utility/macros.h"
#include "../Utility/hash.h"
#include "../Utility/extract.h"

namespace hotia
{

Trinary operator==(const Interval& a, double d)
{
	Trinary def = a.Def();

	// Point interval logic
	if (a.intNum == 1 && EXTRACT(a.infs, 0) == d && EXTRACT(a.sups, 0) == d)
		return def;

	// Perform comparisons
	__m256d dPack = _mm256_set1_pd(d);
	__m256d aboveInf = _mm256_cmp_pd(dPack, a.infs, GREATER_EQUAL);
	__m256d belowSup = _mm256_cmp_pd(dPack, a.sups, LESS_EQUAL);

	__m256d mask = _mm256_and_pd(aboveInf, belowSup);
	Trinary areEqual = SIZED_ANY(mask, a.intNum) ? TF : F;
	return areEqual && def;
}

Trinary operator!=(const Interval& a, double d)
{
	// Point interval logic
	if (a.intNum == 1 && EXTRACT(a.infs, 0) == d && EXTRACT(a.sups, 0) == d)
		return F;

	// Perform comparisons
	__m256d dPack = _mm256_set1_pd(d);
	__m256d aboveInf = _mm256_cmp_pd(dPack, a.infs, GREATER_EQUAL);
	__m256d belowSup = _mm256_cmp_pd(dPack, a.sups, LESS_EQUAL);

	__m256d mask = _mm256_and_pd(aboveInf, belowSup);
	Trinary areNotEqual = SIZED_ANY(mask, a.intNum) ? TF : T;

	return areNotEqual && a.Def();
}

bool operator==(const SingleInterval& a, const SingleInterval& b)
{
	return (a.inf == b.inf) && (a.sup == b.sup) && (a.def == b.def);
}

bool EqualRepresentation(const Interval& a, const Interval& b)
{
	if (a.Num() != b.Num()) return false;
	if (a.Num() == 0) return true;
	if (a.allDef != b.allDef) return false;
	if (a.allCont != b.allCont) return false;

	// Add all intervals to a set
	std::unordered_set<SingleInterval, SingleIntervalHasher> aIntervals, bIntervals;
	for (size_t i = 0; i < a.Num(); i++)
	{
		aIntervals.insert(a[i]);
		bIntervals.insert(b[i]);
	}

	return (aIntervals == bIntervals);
}

} // End namespace hotia