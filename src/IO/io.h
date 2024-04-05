#pragma once
#include <format>

#include "../Interval/Interval.h"

template <>
class std::formatter<hotia::Interval>
{
protected:
	enum OutputOptions : uint32_t {
		MultiLine = 1 << 0,
		AllProperties = 1 << 1,
	};

public:
	constexpr auto parse(auto& ctx)
	{
		auto it = ctx.begin();
		auto end = ctx.end();

		// Check for empty format spec
		if (it == end || *it == '}')
		{
			options = MultiLine | AllProperties;
			return it;
		}

		// Iterate over format spec updating options
		for (; it != end && *it != '}'; ++it)
		{
			switch (*it)
			{
			break; case 'm':
				options |= MultiLine;
			break; case 's':
				options &= ~MultiLine;
			break; case 'p':
				options |= AllProperties;
			break; case 'n':
				options &= ~AllProperties;
			break; default:
				throw std::format_error{ "Invalid Interval format specifier" };
			}
		}

		return it;
	}

	auto format(const hotia::Interval& i, auto& ctx) const
	{
		auto it = ctx.out();

		// Print "{}" for empty interval
		if (i.intNum == 0)
			return std::format_to(it, "{{}}");

		// Print set properties
		if (options & AllProperties)
		{
			if (options & MultiLine)
				it = std::format_to(it, "d: {} c: {}\n", i.allDef, i.allCont);
			else
				it = std::format_to(it, "d: {} c: {} ", i.allDef, i.allCont);
		}

		// Load packs into memory
		double infMem[4];
		_mm256_storeu_pd(infMem, i.infs);

		double supMem[4];
		_mm256_storeu_pd(supMem, i.sups);

		// Display intervals as a set
		if (!(options & MultiLine) && i.intNum > 1)
			*(it++) = '{';

		for (uint32_t intIdx = 0; intIdx < i.intNum; intIdx++)
		{
			// Add newline for MultiLine display

			if (options & MultiLine)
				if (intIdx) *(it++) = '\n';

			// Add comma for SingleLine display
			if (!(options & MultiLine))
				if (intIdx) it = std::format_to(it, ", ");

			if (options & AllProperties)
				it = std::format_to(it, "[{}, {}] d:{}", infMem[intIdx], supMem[intIdx], i.def[intIdx]);
			else
				it = std::format_to(it, "[{}, {}]", infMem[intIdx], supMem[intIdx]);
		}

		// Display intervals as a set
		if (!(options & MultiLine) && i.intNum > 1)
			*(it++) = '}';
		return it;
	}

protected:
	uint32_t options{ MultiLine | AllProperties };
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