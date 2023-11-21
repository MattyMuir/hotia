#pragma once
#include "Trinary.h"
#include "helpers.h"
#include "FixedVector.h"

namespace hotia
{

struct SingleInterval
{
public:
	SingleInterval();
	SingleInterval(double inf_, double sup_);

public:
	double inf, sup;
	Trinary def, cont;
};

class BasicInterval
{
public:
	BasicInterval(double x);
	BasicInterval(const FixedVector<SingleInterval, 16>& ints_);

	BasicInterval operator+(const BasicInterval& other);

protected:
	static FixedVector<SingleInterval, 4> Reduce(const FixedVector<SingleInterval, 16>& ints);

	FixedVector<SingleInterval, 4> ints;

	friend struct std::formatter<hotia::BasicInterval>;
};

} // end namespace hotia

template <>
struct std::formatter<hotia::BasicInterval> : std::formatter<char>
{
	auto format(const hotia::BasicInterval& i, format_context& ctx) const
	{
		auto it = ctx.out();
		for (uint32_t intIdx = 0; intIdx < i.ints.Size(); intIdx++)
		{
			if (intIdx) *(it++) = '\n';
			const auto& intvl = i.ints[intIdx];
			it = std::format_to(it, "[{}, {}] d:{} c:{}", intvl.inf, intvl.sup, intvl.def, intvl.cont);
		}
		return it;
	}
};