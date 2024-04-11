#include "pow.h"

#define SLEEF_STATIC_LIBS
#include <sleef.h>

#include "powconstants.h"

#include "../Utility/macros.h"
#include "../Utility/domain.h"
#include "../Utility/unreachable.h"
#include "../Utility/nudge.h"
#include "../Interleave/interleave.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

class PowBaseSimd
{
public:
	PowBaseSimd(double exponent_)
		: exponent(_mm256_set1_pd(exponent_)) {}

	__m256d operator()(__m256d x) const
	{
		return Sleef_powd4_u10avx2(x, exponent);
	}

protected:
	__m256d exponent;
};

static inline bool IsInteger(double y)
{
	int64_t casted = y;
	double rounded = casted;
	return rounded == y;
}

template <size_t Pow>
static inline __m256d PackIntPow(__m256d x1)
{
	if constexpr (Pow == 2)
	{
		__m256d x2 = _mm256_mul_pd(x1, x1);
		return x2;
	}
	else if constexpr (Pow == 3)
	{
		__m256d x2 = _mm256_mul_pd(x1, x1);
		__m256d x3 = _mm256_mul_pd(x2, x1);
		return x3;
	}
	else if constexpr (Pow == 4)
	{
		__m256d x2 = _mm256_mul_pd(x1, x1);
		__m256d x4 = _mm256_mul_pd(x2, x2);
		return x4;
	}
	else if constexpr (Pow == 5)
	{
		__m256d x2 = _mm256_mul_pd(x1, x1);
		__m256d x4 = _mm256_mul_pd(x2, x2);
		__m256d x5 = _mm256_mul_pd(x4, x1);
		return x5;
	}
	else if constexpr (Pow == 6)
	{
		__m256d x2 = _mm256_mul_pd(x1, x1);
		__m256d x4 = _mm256_mul_pd(x2, x2);
		__m256d x6 = _mm256_mul_pd(x4, x2);
		return x6;
	}
	else if constexpr (Pow == 8)
	{
		__m256d x2 = _mm256_mul_pd(x1, x1);
		__m256d x4 = _mm256_mul_pd(x2, x2);
		__m256d x8 = _mm256_mul_pd(x4, x4);
		return x8;
	}
	else
	{
		static_assert(false, "PackIntPow instantiated with invalid argument");
	}
}

Interval NegIntPow(const Interval& x, int64_t y)
{
	HANDLE_EMPTY(x);

	// Property tracking
	__m256d defInfs = NOT(IntervalContains(x.infs, x.sups, 0.0));
	__m256d defSups = NOT(IntervalEquals(x.infs, x.sups, 0.0));
	auto newDef = PackToTrinaries(defInfs, defSups);
	newDef = Trinary::AndArray(newDef, x.def);

	bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);

	// Constants
	__m256d one = _mm256_set1_pd(1.0);
	
	// Nudge info
	double nudgeFactor = 0.0;
	bool smallNudge = false;

	// Compute powers
	__m256d infsPow, supsPow;
	switch (y)
	{
	case 0:
		unreachable;
	case -1:
		return x;
	case -2:
		infsPow = _mm256_div_pd(one, PackIntPow<2>(x.infs));
		supsPow = _mm256_div_pd(one, PackIntPow<2>(x.sups));
		nudgeFactor = 3.3306690738754696e-16;
		break;
	case -3:
		infsPow = _mm256_div_pd(one, PackIntPow<3>(x.infs));
		supsPow = _mm256_div_pd(one, PackIntPow<3>(x.sups));
		nudgeFactor = 3.3306690738754696e-16;
		break;
	case -4:
		infsPow = _mm256_div_pd(one, PackIntPow<4>(x.infs));
		supsPow = _mm256_div_pd(one, PackIntPow<4>(x.sups));
		nudgeFactor = 3.885780586188048e-16;
		break;
	case -5:
		infsPow = _mm256_div_pd(one, PackIntPow<5>(x.infs));
		supsPow = _mm256_div_pd(one, PackIntPow<5>(x.sups));
		nudgeFactor = 5.551115123125784e-16;
		break;
	case -6:
		infsPow = _mm256_div_pd(one, PackIntPow<6>(x.infs));
		supsPow = _mm256_div_pd(one, PackIntPow<6>(x.sups));
		nudgeFactor = 6.106226635438361e-16;
		break;
	case -8:
		infsPow = _mm256_div_pd(one, PackIntPow<8>(x.infs));
		supsPow = _mm256_div_pd(one, PackIntPow<8>(x.sups));
		nudgeFactor = 8.326672684688674e-16;
		break;
	default:
		UnaryInterleave(PowBaseSimd{ (double)y }, &infsPow, &supsPow, x.infs, x.sups, x.intNum);
		smallNudge = true;
	}

	if (y % 2 == 0) // Non-splitting intereval
	{
		__m256d newInfs = _mm256_min_pd(infsPow, supsPow);
		__m256d newSups = _mm256_max_pd(infsPow, supsPow);

		// Nudging
		if (smallNudge)
		{
			newInfs = Prev(newInfs);
			newSups = Next(newSups);
		}
		else
		{
			newInfs = MulPrev(nudgeFactor, newInfs);
			newSups = MulNext(nudgeFactor, newSups);
		}

		// Blend in x = 0
		static constexpr double Infinity = std::numeric_limits<double>::infinity();
		__m256d x0Val = _mm256_set1_pd(Infinity);
		newSups = _mm256_blendv_pd(x0Val, newSups, defInfs);

		return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
	}
	else // Splitting interval
	{

	}
}

Interval ZeroPow(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Check if all x == 0
	if (SIZED_ALL(IntervalEquals(x.infs, x.sups, 0.0), x.intNum))
		return Interval::Empty();
	
	// Calculate resulting def
	Trinary newDef = x.Def();
	if (SIZED_ANY(IntervalContains(x.infs, x.sups, 0.0), x.intNum))
		newDef.ClearInf();

	bool newAllDef = x.allDef && newDef.Inf();

	// Return
	__m256d one = _mm256_setr_pd(1.0, 0.0, 0.0, 0.0);
	return Interval{ one, one, 1, { newDef, F, F, F }, newAllDef, x.allCont };
}

Interval PosIntPow(const Interval& x, int64_t y)
{
	HANDLE_EMPTY(x);

	// Nudge info
	double nudgeFactor = 0.0;
	bool smallNudge = false;

	// Compute powers
	__m256d infsPow, supsPow;
	switch (y)
	{
	case 0:
		unreachable;
	case 1:
		return x;
	case 2:
		infsPow = PackIntPow<2>(x.infs);
		supsPow = PackIntPow<2>(x.sups);
		smallNudge = true;
		break;
	case 3:
		infsPow = PackIntPow<3>(x.infs);
		supsPow = PackIntPow<3>(x.sups);
		nudgeFactor = 3.3306690738754696e-16;
		break;
	case 4:
		infsPow = PackIntPow<4>(x.infs);
		supsPow = PackIntPow<4>(x.sups);
		nudgeFactor = 3.3306690738754696e-16;
		break;
	case 5:
		infsPow = PackIntPow<5>(x.infs);
		supsPow = PackIntPow<5>(x.sups);
		nudgeFactor = 5.551115123125784e-16;
		break;
	case 6:
		infsPow = PackIntPow<6>(x.infs);
		supsPow = PackIntPow<6>(x.sups);
		nudgeFactor = 5.551115123125784e-16;
		break;
	case 8:
		infsPow = PackIntPow<8>(x.infs);
		supsPow = PackIntPow<8>(x.sups);
		nudgeFactor = 7.771561172376096e-16;
		break;
	default:
		UnaryInterleave(PowBaseSimd{ (double)y }, &infsPow, &supsPow, x.infs, x.sups, x.intNum);
		smallNudge = true;
	}

	// Calculate newInfs and newSups
	__m256d newInfs = _mm256_min_pd(infsPow, supsPow);
	__m256d newSups = _mm256_max_pd(infsPow, supsPow);

	// Nudging
	if (smallNudge)
	{
		newInfs = Prev(newInfs);
		newSups = Next(newSups);
	}
	else
	{
		newInfs = MulPrev(nudgeFactor, newInfs);
		newSups = MulNext(nudgeFactor, newSups);
	}

	// Add zero for even exponents
	if (y % 2 == 0)
	{
		__m256d zero = _mm256_setzero_pd();
		newInfs = _mm256_blendv_pd(newInfs, zero, IntervalContains(x.infs, x.sups, 0.0));
	}

	return Interval{ newInfs, newSups, x.intNum, x.def, x.allDef, x.allCont };
}

Interval IntPow(const Interval& x, int64_t y)
{
	if (y == 0) return ZeroPow(x);
	if (y > 0) return PosIntPow(x, y);
	return NegIntPow(x, y);
}

Interval pow(const Interval& x, double y)
{
	// Special case - sqrt
	if (y == 0.5) return sqrt(x);

	// Special case - integer
	if (std::abs(y) <= MeaningfulParity && IsInteger(y))
		return IntPow(x, (int64_t)y);

	// Undefined for negatives
	HANDLE_EMPTY(x);

	// Determine properties
	auto [defInfs, defSups] = IntervalAbove(x.infs, x.sups, 0.0);
	auto newDef = PackToTrinaries(defInfs, defSups);
	newDef = Trinary::AndArray(newDef, x.def);

	bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);

	// Compute powers
	__m256d newInfs, newSups;
	UnaryInterleave(PowBaseSimd{ y }, &newInfs, &newSups, x.infs, x.sups, x.intNum);

	// If function is decreasing, swap
	if (y < 0) std::swap(newInfs, newSups);

	// Nudging
	newInfs = Prev(newInfs);
	newSups = Next(newSups);

	// Blend in x = 0
	if (y < 0)
	{
		static constexpr double Infinity = std::numeric_limits<double>::infinity();
		__m256d x0Val = _mm256_set1_pd(Infinity);
		newSups = _mm256_blendv_pd(x0Val, newSups, defInfs);
	}
	else
	{
		__m256d x0Val = _mm256_setzero_pd();
		newInfs = _mm256_blendv_pd(x0Val, newInfs, defInfs);
	}

	return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
}

} // End namespace hotia