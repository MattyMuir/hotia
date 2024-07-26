#pragma once
#include <array>
#include <format>
#include <cstdint>

static constexpr uint8_t INFMASK = 0b01;
static constexpr uint8_t SUPMASK = 0b10;

enum TrinaryImpl : uint8_t { F = 0b00, TF = 0b10, T = 0b11, AndOrInvariant = 0b01 };

class Trinary
{
public:
	Trinary();
	Trinary(bool val);
	Trinary(bool inf, bool sup);
	Trinary(TrinaryImpl val);

	// Getters
	bool Inf() const;
	bool Sup() const;
	uint8_t State() const;

	// Setters
	void ClearInf();

	void VerifyState() const;

	bool operator==(Trinary other) const;
	Trinary operator||(Trinary other) const;
	Trinary operator&&(Trinary other) const;
	Trinary operator!() const;
	static Trinary AndOr(Trinary a, Trinary b);
	static std::array<Trinary, 4> AndArray(std::array<Trinary, 4> a, std::array<Trinary, 4> b);

	Trinary& operator|=(Trinary other);
	Trinary& operator&=(Trinary other);

protected:
	TrinaryImpl state;

	friend struct std::formatter<Trinary>;
};