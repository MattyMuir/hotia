#include "hash.h"

#include <functional>

#include "../Reduction/reduce4.h"
#include "macros.h"

namespace hotia
{

template <class T, class Hasher = std::hash<T>>
void HashCombine(size_t& seed, const T& v)
{
	Hasher hasher;
	seed ^= hasher(v) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
}

size_t TrinaryHasher::operator()(Trinary t) const
{
	return std::hash<uint8_t>{}(t.State());
}

size_t SingleIntervalHasher::operator()(const SingleInterval& interval) const
{
	size_t hash = 0;
	HashCombine(hash, interval.inf);
	HashCombine(hash, interval.sup);
	HashCombine<Trinary, TrinaryHasher>(hash, interval.def);
	return hash;
}

size_t IntervalHasher::operator()(const hotia::Interval& interval) const
{
	if (interval.IsEmpty())
		return 0;

	hotia::Interval reduced = Reduce4(interval.infs, interval.sups, interval.def.data(), interval.allDef, interval.allCont, interval.intNum);
	STOREN(reduced.infs, infs);
	STOREN(reduced.sups, sups);

	size_t hash = 0;
	for (size_t i = 0; i < reduced.intNum; i++)
	{
		HashCombine(hash, infsMem[i]);
		HashCombine(hash, supsMem[i]);
		HashCombine<Trinary, TrinaryHasher>(hash, reduced.def[i]);
	}
	HashCombine(hash, reduced.allDef);
	HashCombine(hash, reduced.allCont);

	return hash;
}

} // End namespace hotia