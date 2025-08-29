#include "../Interval/Interval.h"

#include <cassert>

#include "../Utility/macros.h"
#include "../Utility/extract.h"
#include "../Utility/nudge.h"
#include "../Utility/horizontal.h"

namespace hotia
{

Interval::Interval(double x)
	: infs(PACK(x, 0, 0, 0)), sups(PACK(x, 0, 0, 0)), intNum(1), def({ T, T, T, T }), allDef(true), allCont(true)
{
	// === Constants ===
	__m256d inf = _mm256_set1_pd(std::numeric_limits<double>::infinity());
	__m256d negInf = _mm256_set1_pd(-std::numeric_limits<double>::infinity());
	__m256d dblMin = _mm256_set1_pd(std::numeric_limits<double>::lowest());
	__m256d dblMax = _mm256_set1_pd(std::numeric_limits<double>::max());
	// =================

	// Fix infinity point intervals
	infs = _mm256_blendv_pd(infs, dblMax, _mm256_cmp_pd(infs, inf, EQUAL));
	sups = _mm256_blendv_pd(sups, dblMin, _mm256_cmp_pd(sups, negInf, EQUAL));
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
	uint32_t mask = (1ULL << (intNum * 8)) - 1;
	uint32_t defPack = std::bit_cast<uint32_t>(def);
	return (mask & defPack) == 0;
}

bool Interval::Continuous() const
{
	return allCont;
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

Trinary Interval::Def() const
{
	if (intNum == 0) return F;

	// Cast def to 32 bit integer
	uint32_t pack = std::bit_cast<uint32_t>(def);

	// Horizontally reduce with AndOr
	uint32_t containerMask = (1ULL << (intNum * 8)) - 1;
	Trinary ret = HAndOr(pack, containerMask);

	// Clear inf if allDef is false
	if (!allDef) ret.ClearInf();

	return ret;
}

std::optional<double> Interval::GetPoint() const
{
	if (!allCont || !allDef || intNum != 1)
		return std::nullopt;

	double inf = EXTRACT(infs, 0);
	double sup = EXTRACT(sups, 0);

	if (inf != sup)
		return std::nullopt;

	return inf;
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
	for (size_t i = 0; i < intNum; i++)
		def[i].VerifyState();
}

Interval::Interval()
	: intNum(0) {}

Interval::Interval(__m256d infs_, __m256d sups_, size_t intNum_)
	: infs(infs_), sups(sups_), intNum(intNum_), def({ T, T, T, T }), allDef(true), allCont(true)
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