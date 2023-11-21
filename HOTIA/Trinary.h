#pragma once
#include <cstdint>
#include <format>

static constexpr uint8_t INFMASK = 0b01;
static constexpr uint8_t SUPMASK = 0b10;

enum TrinaryImpl : uint8_t { F = 0b00, TF = 0b10, T = 0b11 };

class Trinary
{
public:
	Trinary();
	Trinary(bool val);
	Trinary(bool inf, bool sup);
	Trinary(TrinaryImpl val);

	bool Inf() const;
	bool Sup() const;

	Trinary operator||(Trinary other);
	Trinary operator&&(Trinary other);
	static Trinary AndOr(Trinary a, Trinary b);

	Trinary& operator|=(Trinary other);
	Trinary& operator&=(Trinary other);

protected:
	TrinaryImpl state;

	friend struct std::formatter<Trinary>;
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