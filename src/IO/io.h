#pragma once
#include <format>

#include "../Interval/Interval.h"

template <>
struct std::formatter<hotia::Interval> : std::formatter<char>
{
	auto format(const hotia::Interval& i, auto& ctx) const
	{
		auto it = ctx.out();

		// Print "{}" for empty interval
		if (i.intNum == 0)
			return std::format_to(it, "{{}}");

		// Print set properties
		// TODO add support for one-line printing
		//it = std::format_to(it, "d: {} c: {}\n", i.allDef, i.allCont);
		//it = std::format_to(it, "d: {} c: {} ", i.allDef, i.allCont);

		// Load packs into memory
		double infMem[4];
		_mm256_storeu_pd(infMem, i.infs);

		double supMem[4];
		_mm256_storeu_pd(supMem, i.sups);

		for (uint32_t intIdx = 0; intIdx < i.intNum; intIdx++)
		{
			if (intIdx) *(it++) = '\n';
			//it = std::format_to(it, "[{}, {}] d:{}", infMem[intIdx], supMem[intIdx], i.def[intIdx]);
			it = std::format_to(it, "[{}, {}]", infMem[intIdx], supMem[intIdx]);
		}
		return it;
	}
};

template<>
struct std::formatter<Trinary> : std::formatter<const char*>
{
	auto format(Trinary c, auto& ctx) const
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