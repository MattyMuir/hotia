#include "addsub.h"

#include "nudge.h"
#include "pairwise.h"
#include "reduction.h"
#include "addsub.h"

namespace hotia
{

Interval operator+(const Interval& a, const Interval& b)
{
	// Addition and nudging
	auto infs = PairwiseCombine<std::plus>(a.infs, b.infs, a.intNum, b.intNum);
	for (size_t pi = 0; pi < 4; pi++) infs[pi] = Prev(infs[pi]); // TODO - Only compute infs/sups for necessary packs

	auto sups = PairwiseCombine<std::plus>(a.sups, b.sups, a.intNum, b.intNum);
	for (size_t pi = 0; pi < 4; pi++) sups[pi] = Next(sups[pi]);

	std::array<Trinary, 16> def, cont;

	// Property tracking
	size_t idx = 0;
	for (size_t aIdx = 0; aIdx < a.intNum; aIdx++)
	{
		for (size_t bIdx = 0; bIdx < b.intNum; bIdx++)
		{
			def[idx] = a.def[aIdx] && b.def[bIdx];
			cont[idx] = Trinary{ a.cont[aIdx].Inf() && b.cont[bIdx].Inf(), true};
			idx++;
		}
	}

	// Reduction
	return Reduce(infs, sups, def.data(), cont.data(), a.intNum * b.intNum);
}

Interval operator-(const Interval& a, const Interval& b)
{
	// Subtraction and nudging
	auto infs = PairwiseCombine<std::minus>(a.infs, b.sups, a.intNum, b.intNum);
	for (size_t pi = 0; pi < 4; pi++) infs[pi] = Prev(infs[pi]);

	auto sups = PairwiseCombine<std::minus>(a.sups, b.infs, a.intNum, b.intNum);
	for (size_t pi = 0; pi < 4; pi++) sups[pi] = Next(sups[pi]);

	std::array<Trinary, 16> def, cont;

	// Property tracking
	size_t idx = 0;
	for (size_t aIdx = 0; aIdx < a.intNum; aIdx++)
	{
		for (size_t bIdx = 0; bIdx < b.intNum; bIdx++)
		{
			def[idx] = a.def[aIdx] && b.def[bIdx];
			cont[idx] = Trinary{ a.cont[aIdx].Inf() && b.cont[bIdx].Inf(), true };
			idx++;
		}
	}

	// Reduction
	return Reduce(infs, sups, def.data(), cont.data(), a.intNum * b.intNum);
}

} // End namespace hotia