#pragma once
#include <format>
#include <utility>

#include <cstdint>

namespace hotia
{
	enum ThreeValBoolInit { T = 0b11, TF = 0b10, F = 0b00 };

	struct ThreeValuedBool
	{
		ThreeValuedBool(bool b);
		ThreeValuedBool(bool inf_, bool sup_);
		ThreeValuedBool(ThreeValBoolInit init);

		bool DefinitelyFalse() const;
		bool Indeterminate() const;
		bool DefinitelyTrue() const;

		bool inf, sup;
	};
}

template<>
struct std::formatter<hotia::ThreeValuedBool> : std::formatter<char>
{
	auto format(hotia::ThreeValuedBool b, format_context& ctx) const
	{
		if (b.DefinitelyFalse()) return std::format_to(ctx.out(), "F");
		if (b.Indeterminate()) return std::format_to(ctx.out(), "TF");
		if (b.DefinitelyTrue()) return std::format_to(ctx.out(), "T");
		std::unreachable();
	}
};