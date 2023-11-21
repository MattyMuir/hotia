#include "BasicInterval.h"

#include <compare>
#include <algorithm>

namespace hotia
{

SingleInterval::SingleInterval()
	: inf(0.0), sup(0.0), def(T), cont(T) {}

SingleInterval::SingleInterval(double inf_, double sup_)
	: inf(inf_), sup(sup_), def(T), cont(T) {}

BasicInterval::BasicInterval(double x)
{
	ints.Push({ x, x });
}

BasicInterval::BasicInterval(const FixedVector<SingleInterval, 16>& ints_)
{

}

BasicInterval BasicInterval::operator+(const BasicInterval& other)
{
	FixedVector<SingleInterval, 16> sums;

	for (uint32_t aIdx = 0; aIdx < intNum; aIdx++)
	{
		const auto& aInt = ints[aIdx];
		for (uint32_t bIdx = 0; bIdx < other.intNum; bIdx++)
		{
			const auto& bInt = other.ints[bIdx];
			sums.Push({ prev(aInt.inf + bInt.inf), next(aInt.sup + bInt.sup) });
		}
	}

	return { sums };
}
} // end namespace hotia