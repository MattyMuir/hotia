#pragma once
#include <format>

#include "Interval.h"

template <>
struct std::formatter<hotia::Interval> : std::formatter<char>
{
	auto format(const hotia::Interval& i, format_context& ctx) const
	{
		// Load packs into memory
		double infMem[4];
		_mm256_storeu_pd(infMem, i.infs);

		double supMem[4];
		_mm256_storeu_pd(supMem, i.sups);

		auto it = ctx.out();
		for (uint32_t intIdx = 0; intIdx < i.intNum; intIdx++)
		{
			if (intIdx) *(it++) = '\n';
			it = std::format_to(it, "[{}, {}] d:{} c:{}", infMem[intIdx], supMem[intIdx], i.def[intIdx], i.cont[intIdx]);
		}
		return it;
	}
};

template<>
struct std::formatter<Trinary> : std::formatter<const char*>
{
	auto format(Trinary c, format_context& ctx) const
	{
		switch (c.state)
		{
		case F:
			return std::format_to(ctx.out(), "F");
		case TF:
			return std::format_to(ctx.out(), "TF");
		case T:
			return std::format_to(ctx.out(), "T");
		default:
			return std::format_to(ctx.out(), "Invalid Trinary");
		}
	}
};