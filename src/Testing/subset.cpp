#include "subset.h"

#include "../Reduction/reduction.h"

namespace hotia
{

Interval Union(const Interval& a, const Interval& b)
{
	bool newAllDef = a.allDef && b.allDef;
	bool newAllCont = a.allCont && b.allCont;

	double newInfsMem[8], newSupsMem[8];
	std::array<Trinary, 8> newDef;

	// Copy endpoints from 'a'
	_mm256_storeu_pd(newInfsMem, a.infs);
	_mm256_storeu_pd(newSupsMem, a.sups);
	memcpy(newDef.data(), a.def.data(), a.intNum);

	// Copy endpoints from 'b'
	_mm256_storeu_pd(newInfsMem + a.intNum, b.infs);
	_mm256_storeu_pd(newSupsMem + a.intNum, b.sups);
	memcpy(newDef.data() + a.intNum, b.def.data(), b.intNum);

	// Load to packs
	__m256d newInfs[2], newSups[2];
	for (size_t i = 0; i < 2; i++)
	{
		newInfs[i] = _mm256_loadu_pd(newInfsMem + i * 4);
		newSups[i] = _mm256_loadu_pd(newSupsMem + i * 4);
	}

	return Reduce(newInfs, newSups, newDef.data(), newAllDef, newAllCont, a.intNum + b.intNum);
}

bool IsSubset(const Interval& parent, const Interval& child)
{
	if (parent.IsEmpty() && child.IsEmpty()) return true;
	hotia::Interval combined = Union(parent, child);
	combined.allCont = parent.allCont;
	return EqualRepresentation(parent, combined);
}

Interval ToSingle(const Interval& x)
{
	if (x.IsEmpty()) return Interval::Empty();
	return hotia::Interval{ x.Inf(), x.Sup(), x.Def(), x.Continuous() };
}

} // End namespace hotia