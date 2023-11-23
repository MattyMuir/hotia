#include "add.h"

#include "nudge.h"
#include "pairwise.h"

namespace hotia
{

Interval operator+(const Interval& a, const Interval& b)
{
	// Addition and nudging
	auto infs = PairwiseCombine<std::plus>(a.infs, b.infs, a.intNum, b.intNum);
	for (size_t pi = 0; pi < 4; pi++) infs[pi] = Prev(infs[pi]);

	auto sups = PairwiseCombine<std::plus>(a.sups, b.sups, a.intNum, b.intNum);
	for (size_t pi = 0; pi < 4; pi++) sups[pi] = Next(sups[pi]);

	// Property tracking

	// Reduction

}

} // End namespace hotia