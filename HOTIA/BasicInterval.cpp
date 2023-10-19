#include "BasicInterval.h"

#include <compare>
#include <algorithm>

namespace hotia
{
auto RichEndpoint::operator<=>(const RichEndpoint& other) const
{
	return val <=> other.val;
}

SingleInterval::SingleInterval()
	: inf(0.0), sup(0.0), info({ T, T })
{

}

SingleInterval::SingleInterval(double inf_, double sup_)
	: inf(inf_), sup(sup_), info({ T, T })
{

}

RichEndpoint SingleInterval::GetInf() const
{
	return { inf, info };
}

RichEndpoint SingleInterval::GetSup() const
{
	return { sup, info};
}

BasicInterval::BasicInterval(double x)
	: intNum(1)
{
	ints[0].inf = x;
	ints[0].sup = x;
}

BasicInterval::BasicInterval(std::vector<SingleInterval> ints_)
{
	// If there are more than 4 intervals, reduce to <= 4
	// if (ints_.size() > 4) ints_ = Reduce(ints_);

	// Copy intervals into object
	for (size_t i = 0; i < ints_.size(); i++) ints[i] = ints_[i];
	intNum = ints_.size();
}

BasicInterval BasicInterval::operator+(const BasicInterval& other)
{
	std::vector<SingleInterval> sums;
	sums.reserve(intNum * other.intNum);

	for (uint32_t aIdx = 0; aIdx < intNum; aIdx++)
	{
		const auto& aInt = ints[aIdx];
		for (uint32_t bIdx = 0; bIdx < other.intNum; bIdx++)
		{
			const auto& bInt = other.ints[bIdx];
			sums.push_back({ prev(aInt.inf + bInt.inf), next(aInt.sup + bInt.sup) });
		}
	}

	return { sums };
}
} // end namespace hotia