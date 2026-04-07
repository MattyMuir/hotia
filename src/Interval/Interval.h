#pragma once
#include <vector>
#include <array>
#include <format>
#include <immintrin.h>
#include <optional>

#include "../Trinary/Trinary.h"

namespace hotia
{

class Interval;
template <typename DistType>
Interval Random(size_t maxNum, DistType dist, bool exactNum = false);

struct SingleInterval
{
	double inf, sup;
	Trinary def;
};

class Interval
{
public:
	// Public Constructors
	explicit Interval(double x);
	Interval(double inf, double sup);
	Interval(const std::vector<std::pair<double, double>>& intervals);
	Interval(double inf, double sup, Trinary def, bool allCont_);

	// Constants
	static Interval Empty();

	// Getters
	size_t Num() const;
	bool IsEmpty() const;
	bool Continuous() const;
	double Inf() const;
	double Sup() const;
	Trinary Def() const;
	std::optional<double> GetPoint() const;

	void VerifyState() const;

	// Extraction Interface
	SingleInterval operator[](size_t idx) const;

protected:
	__m256d infs, sups;
	size_t intNum;
	std::array<Trinary, 4> def;
	bool allDef, allCont;

	// === Internal Constructors ===
	Interval();
	Interval(__m256d infs_, __m256d sups_, size_t intNum_);
	Interval(__m256d infs_, __m256d sups_, size_t intNum_, std::array<Trinary, 4> def_, bool allDef_, bool allCont_);

	// === Friends ===
	// General internal
	friend Interval Reduce(__m256d* infs, __m256d* sups, const std::array<Trinary, 16>& def, bool allDef, bool allCont, size_t num);
	template <size_t Num> friend Interval Reduce4Fixed(__m256d infs, __m256d sups, std::array<Trinary, 4> def, bool allDef, bool allCont);
	friend void PreReduction(Interval& x, Interval& y);
	friend Interval CompressInterval(const Interval& x, __m256d mask);

	// Arithmetic
	friend Interval add(const Interval& a, const Interval& b);
	friend Interval add1(const Interval& a, const Interval& b);
	friend Interval add(const Interval& a, double d);
	friend Interval sub(const Interval& a, const Interval& b);
	friend Interval sub1(const Interval& a, const Interval& b);
	friend Interval sub(const Interval& a, double d);
	friend Interval sub(double d, const Interval& a);
	friend Interval minus(const Interval& x);
	friend Interval mul(const Interval& a, const Interval& b);
	friend Interval mul1(const Interval& a, const Interval& b);
	friend Interval MulZero(const Interval& a);
	friend Interval mul(const Interval& a, double d);
	friend Interval Reciprocal(const Interval& x);
	friend Interval Reciprocalv2(const Interval& x);
	friend Interval div(const Interval& a, const Interval& b);
	friend Interval div1(const Interval& a, const Interval& b);
	friend Interval div(const Interval& a, double d);
	friend Interval div(double d, const Interval& a);

	// Trigonometry
	friend Interval sin(const Interval& x);
	friend Interval cos(const Interval& x);
	friend Interval tan(const Interval& x);
	friend Interval asin(const Interval& x);
	friend Interval acos(const Interval& x);
	friend Interval atan(const Interval& x);
	friend Interval sinh(const Interval& x);
	friend Interval cosh(const Interval& x);
	friend Interval tanh(const Interval& x);
	friend Interval asinh(const Interval& x);
	friend Interval acosh(const Interval& x);
	friend Interval atanh(const Interval& x);
	friend Interval atan2(const Interval& x, const Interval& y);
	friend Interval atan2x0(const Interval& y);
	friend Interval atan2(double x, const Interval& y);
	friend Interval atan2y0(const Interval& x);
	friend Interval atan2ypos(const Interval& x, double y);
	friend Interval atan2yneg(const Interval& x, double y);

	// Exponential
	friend Interval sqrt(const Interval& x);
	friend Interval exp(const Interval& x);

	// Logs
	friend Interval LogImpl(const Interval& x, bool nudge);
	friend Interval log(const Interval& x);
	friend Interval log2(const Interval& x);
	friend Interval log10(const Interval& x);
	friend Interval log(const Interval& b, const Interval& x);
	friend Interval log(double b, const Interval& x);
	friend Interval log(const Interval& b, double x);

	// Pow base
	friend Interval pow(const Interval& x, double y);
	friend Interval NegIntPow(const Interval& x, int64_t y);
	friend Interval ZeroPow(const Interval& x);
	friend Interval PosIntPow(const Interval& x, int64_t y);

	// Pow exp
	friend Interval pow(double x, const Interval& y);
	friend Interval NegPowExp(double x, const Interval& y);
	friend Interval NegOnePowExp(const Interval& y);
	friend Interval ZeroPowExp(const Interval& y);
	friend Interval PosPowExp(double x, const Interval& y);

	// Pow AB
	friend Interval pow(const Interval& x, const Interval& y);

	// Lambert W
	friend Interval lambertw(const Interval& branch, const Interval& x);
	friend Interval LambertW0(const Interval& x);
	friend Interval LambertWM1(const Interval& x);

	// Special
	friend Interval abs(const Interval& x);
	friend Interval sign(const Interval& x);
	friend Interval PerfectRound(__m256d infs, size_t num, __m256d dels, uint32_t def, bool allDef, bool allCont);
	template <typename RoundOp> friend Interval DoRound(const Interval& x);
	friend Interval floor(const Interval& x);
	friend Interval ceil(const Interval& x);
	friend Interval round(const Interval& x);
	friend Interval trunc(const Interval& x);
	friend Interval gamma(const Interval& x);
	friend Interval min(const Interval& a, const Interval& b);
	friend Interval min(const Interval& a, double d);
	friend Interval max(const Interval& a, const Interval& b);
	friend Interval max(const Interval& a, double d);
	friend Interval erf(const Interval& x);
	friend Interval erfc(const Interval& x);
	friend Interval gcd(const Interval& a, const Interval& b);
	friend Interval mod(const Interval& x, const Interval& y);
	friend Interval mod(const Interval& x, double y);
	friend Interval modx0(const Interval& y);
	friend Interval mod(double x, const Interval& y);

	// Comparison
	friend bool EqualRepresentation(const Interval& a, const Interval& b);
	friend Trinary operator<(const Interval& a, double d);
	friend Trinary operator<=(const Interval& a, double d);
	friend Trinary operator==(const Interval& a, double d);
	friend Trinary operator!=(const Interval& a, double d);
	friend Trinary operator>=(const Interval& a, double d);
	friend Trinary operator>(const Interval& a, double d);

	// Testing
	friend Interval NaiveReduce(const std::vector<SingleInterval>& intervals, bool allDef, bool allCont);
	friend Interval Union(const Interval& a, const Interval& b);
	friend bool IsSubset(const Interval& parent, const Interval& child);
	
	// Random
	template <typename DistType> friend Interval Random(size_t num, DistType dist, bool exactNum);
	template <typename DistType> friend Interval RandomClean(size_t num, DistType dist);
	template <template<typename> class DistTy> friend class SampleDistribution;
	template <template<typename> class DistTy> friend class IntSampleDistribution;
	template <template<typename> class DistTy> friend class SubsetDistribution;

	// Utility and IO
	friend struct IntervalHasher;
	friend struct std::formatter<Interval>;
};

} // End namespace hotia