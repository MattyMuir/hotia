#pragma once
#include <array>
#include <immintrin.h>

#include "Trinary.h"

namespace hotia
{

class Interval
{
protected:
	using PackTy = __m256d;
	using ImmPair = std::pair<int32_t, int32_t>;

public:
	// Public Constructors
	Interval(double x);
	Interval(double inf, double sup);

protected:
	PackTy infs, sups;
	size_t intNum;
	std::array<Trinary, 4> def{ T, T, T, T };
	std::array<Trinary, 4> cont{ T, T, T, T };

protected:
	// Internal Constructors
	Interval();
	Interval(double inf, double sup, Trinary def, Trinary cont);

	friend Interval operator+(const Interval& a, const Interval& b);
	friend struct std::formatter<hotia::Interval>;
};

} // End namespace hotia