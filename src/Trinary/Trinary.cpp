#include "../Trinary/Trinary.h"

#include <cassert>
#include <bit>

#include "../Utility/unreachable.h"

Trinary::Trinary() {}

Trinary::Trinary(bool val)
	: state((TrinaryImpl)(val * 3)) {}

Trinary::Trinary(bool inf, bool sup)
	: state((TrinaryImpl)(inf + sup * 2)) {}

Trinary::Trinary(TrinaryImpl val)
	: state(val) {}

bool Trinary::Inf() const
{
	return state & INFMASK;
}

bool Trinary::Sup() const
{
	return state & SUPMASK;
}

uint8_t Trinary::State() const
{
	return (uint8_t)state;
}

void Trinary::ClearInf()
{
	state = (TrinaryImpl)(state & ~INFMASK);
}

void Trinary::VerifyState() const
{
	[[maybe_unused]] bool stateIsValid = (state == F || state == TF || state == T);
	assert(stateIsValid);
}

bool Trinary::operator==(Trinary other) const
{
	return state == other.state;
}

Trinary Trinary::operator||(Trinary other) const
{
	return (TrinaryImpl)(state | other.state);
}

Trinary Trinary::operator&&(Trinary other) const
{
	return (TrinaryImpl)(state & other.state);
}

Trinary Trinary::operator!() const
{
	switch (state)
	{
	case F:
		return T;
	case TF:
		return TF;
	case T:
		return F;
	default: unreachable;
	}
}

Trinary Trinary::AndOr(Trinary a, Trinary b)
{
	TrinaryImpl newState = (TrinaryImpl)(((a.state & b.state) & INFMASK) | ((a.state | b.state) & SUPMASK));
	return newState;
}

std::array<Trinary, 4> Trinary::AndArray(std::array<Trinary, 4> a, std::array<Trinary, 4> b)
{
	uint32_t aPunn = std::bit_cast<uint32_t>(a);
	uint32_t bPunn = std::bit_cast<uint32_t>(b);
	uint32_t anded = aPunn & bPunn;
	return std::bit_cast<std::array<Trinary, 4>>(anded);
}

Trinary& Trinary::operator|=(Trinary other)
{
	state = (TrinaryImpl)(state | other.state);
	return *this;
}

Trinary& Trinary::operator&=(Trinary other)
{
	state = (TrinaryImpl)(state & other.state);
	return *this;
}