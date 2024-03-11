#include "../Trinary/Trinary.h"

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

Trinary Trinary::AndOr(Trinary a, Trinary b)
{
	TrinaryImpl newState = (TrinaryImpl)(((a.state & b.state) & INFMASK) | ((a.state | b.state) & SUPMASK));
	return newState;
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