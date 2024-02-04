#include "hash.h"

#include <functional>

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
	HashCombine<Trinary, TrinaryHasher>(hash, interval.cont);
	return hash;
}

} // End namespace hotia