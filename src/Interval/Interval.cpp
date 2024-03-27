#include "../Interval/Interval.h"

#include <cassert>

#include "../Utility/macros.h"
#include "../Utility/extract.h"
#include "../Utility/nudge.h"

namespace hotia
{

Interval::Interval(double x)
	: infs(PACK(x, 0, 0, 0)), sups(PACK(x, 0, 0, 0)), intNum(1), def({ T, T, T, T }), allDef(true), allCont(true)
{
#ifdef HOTIA_DEBUG
	VerifyState();
#endif
}

Interval::Interval(double inf, double sup)
	: infs(PACK(inf, 0, 0, 0)), sups(PACK(sup, 0, 0, 0)), intNum(1), def({ T, T, T, T }), allDef(true), allCont(true)
{
#ifdef HOTIA_DEBUG
	VerifyState();
#endif
}

Interval::Interval(const std::vector<std::pair<double, double>>& intervals)
	: intNum(intervals.size()), def({ T, T, T, T }), allDef(true), allCont(true)
{
	assert(intervals.size() <= 4);

	double infsMem[4];
	double supsMem[4];
	for (size_t i = 0; i < intervals.size(); i++)
	{
		assert(intervals[i].first <= intervals[i].second);

		infsMem[i] = intervals[i].first;
		supsMem[i] = intervals[i].second;
	}

	infs = _mm256_loadu_pd(infsMem);
	sups = _mm256_loadu_pd(supsMem);
}

Interval::Interval(double inf, double sup, Trinary def, bool allCont_)
	: infs(PACK(inf, 0, 0, 0)), sups(PACK(sup, 0, 0, 0)), intNum(1),
	def{ def, T, T, T }, allDef(def == T), allCont(allCont_)
{
#ifdef HOTIA_DEBUG
	VerifyState();
#endif
}

Interval Interval::Empty()
{
	return { _mm256_setzero_pd(), _mm256_setzero_pd(), 0, { F, F, F, F }, false, false };
}

size_t Interval::Num() const
{
	return intNum;
}

bool Interval::IsEmpty() const
{
	return intNum == 0;
}

bool Interval::Continuous() const
{
	return allCont;
}

static inline double HMin(__m256d p)
{
	__m256d shuf = _mm256_permute4x64_pd(p, 0b00'00'11'10);
	__m256d mins = _mm256_min_pd(p, shuf);
	shuf = _mm256_permute_pd(mins, 1);
	mins = _mm256_min_pd(mins, shuf);
	return EXTRACT(mins, 0);
}

static inline double HMax(__m256d p)
{
	__m256d shuf = _mm256_permute4x64_pd(p, 0b00'00'11'10);
	__m256d maxes = _mm256_max_pd(p, shuf);
	shuf = _mm256_permute_pd(maxes, 1);
	maxes = _mm256_max_pd(maxes, shuf);
	return EXTRACT(maxes, 0);
}

double Interval::Inf() const
{
	if (intNum == 0) return 0.0;

	// Get container mask
	static constexpr uint64_t u64max = std::numeric_limits<uint64_t>::max();
	static constexpr uint64_t maskArr[8] = {u64max, u64max, u64max, u64max, 0, 0, 0, 0};
	__m256d containerMask = _mm256_loadu_pd((const double*)maskArr + 4 - intNum);

	// Blend with inf
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d infsCopy = _mm256_blendv_pd(_mm256_set1_pd(Infinity), infs, containerMask);

	// Calculate hmin
	return HMin(infsCopy);
}

double Interval::Sup() const
{
	if (intNum == 0) return 0.0;

	// Get container mask
	static constexpr uint64_t u64max = std::numeric_limits<uint64_t>::max();
	static constexpr uint64_t maskArr[8] = { u64max, u64max, u64max, u64max, 0, 0, 0, 0 };
	__m256d containerMask = _mm256_loadu_pd((const double*)maskArr + 4 - intNum);

	// Blend with -inf
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d supsCopy = _mm256_blendv_pd(_mm256_set1_pd(-Infinity), sups, containerMask);

	// Calculate hmax
	return HMax(supsCopy);
}

static inline uint8_t HAnd(uint32_t x)
{
	uint32_t shuf = x >> 16;
	uint32_t anded = x & shuf;
	shuf = anded >> 8;
	return (uint8_t)(shuf & anded);
}

static inline uint8_t HOr(uint32_t x)
{
	uint32_t shuf = x >> 16;
	uint32_t ored = x | shuf;
	shuf = ored >> 8;
	return (uint8_t)(shuf | ored);
}

Trinary Interval::Def() const
{
	if (intNum == 0) return F;
	uint32_t pack = std::bit_cast<uint32_t>(def);

	uint32_t containerMask = (1ULL << (intNum * 8)) - 1;

	// Clear inactive cells
	pack &= containerMask;

	// Insert AndOr invariant into inactive cells
	uint32_t invariant = 0x01'01'01'01;
	pack |= invariant & ~containerMask;

	uint8_t newInf = HAnd(pack);
	uint8_t newSup = HOr(pack);
	uint8_t newState = (newInf & INFMASK) | (newSup & SUPMASK);

	if (!allDef) newState &= ~INFMASK;

	return (TrinaryImpl)newState;
}

void Interval::VerifyState() const
{
	// intNum is valid
	assert(intNum <= 4);

	// No NaNs
	[[maybe_unused]] __m256d isNan = IsNaN(infs);
	isNan = _mm256_or_pd(isNan, IsNaN(sups));
	assert(SIZED_NONE(isNan, intNum));

	// infs <= sups
	[[maybe_unused]] __m256d ordered = _mm256_cmp_pd(infs, sups, LESS_EQUAL);
	assert(SIZED_ALL(ordered, intNum));

	// No infinity point intervals
	__m256d isInfinity = IsInfinity(infs);
	isInfinity = _mm256_or_pd(isInfinity, IsNegInfinity(sups));
	assert(SIZED_NONE(isInfinity, intNum));

	// Verify state of all trinaries
	for (size_t i = 0; i < intNum; i++) def[i].VerifyState();
}

Interval::Interval()
	: intNum(0) {}

Interval::Interval(__m256d infs_, __m256d sups_, size_t intNum_)
	: infs(infs_), sups(sups_), intNum(intNum_)
{
#ifdef HOTIA_DEBUG
	VerifyState();
#endif
}

Interval::Interval(__m256d infs_, __m256d sups_, size_t intNum_, std::array<Trinary, 4> def_, bool allDef_, bool allCont_)
	: infs(infs_), sups(sups_), intNum(intNum_), def(def_), allDef(allDef_), allCont(allCont_)
{
#ifdef HOTIA_DEBUG
	VerifyState();
#endif
}

} // End namespace hotia