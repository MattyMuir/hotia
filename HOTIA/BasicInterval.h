#pragma once
#include <vector>
#include <array>

#include "ThreeValuedBool.h"
#include "helpers.h"

namespace hotia
{
struct TrackedInfo
{
	ThreeValuedBool def = T, cont = T;
};

// This struct holds the info of a single interval endpoint, along with some tracked info
struct RichEndpoint
{
	double val;
	TrackedInfo info;
	auto operator<=>(const RichEndpoint& other) const;
};

struct SingleInterval
{
public:
	SingleInterval();
	SingleInterval(double inf_, double sup_);

	RichEndpoint GetInf() const;
	RichEndpoint GetSup() const;

public:
	double inf, sup;
	TrackedInfo info;
};

class BasicInterval
{
public:
	BasicInterval(double x);
	BasicInterval(std::vector<SingleInterval> ints_);

	BasicInterval operator+(const BasicInterval& other);

	std::array<SingleInterval, 4> ints;
	size_t intNum;
};

} // end namespace hotia

template <>
struct std::formatter<hotia::BasicInterval> : std::formatter<char>
{
	auto format(const hotia::BasicInterval& i, format_context& ctx) const
	{
		auto it = ctx.out();
		for (uint32_t intIdx = 0; intIdx < i.intNum; intIdx++)
		{
			if (intIdx) *(it++) = '\n';
			it = std::format_to(it, "[{}, {}] d:{} c:{}", i.ints[intIdx].inf, i.ints[intIdx].sup, i.ints[intIdx].info.def, i.ints[intIdx].info.cont);
		}
		return it;
	}
};