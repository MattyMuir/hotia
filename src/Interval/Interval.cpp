#include "../Interval/Interval.h"

#include <cassert>

#include "../Utility/macros.h"

namespace hotia
{

Interval::Interval(double x)
	: infs(PACK(x, 0, 0, 0)), sups(PACK(x, 0, 0, 0)), intNum(1), def({ T, T, T, T }), allDef(true), allCont(true) {}

Interval::Interval(double inf, double sup)
	: infs(PACK(inf, 0, 0, 0)), sups(PACK(sup, 0, 0, 0)), intNum(1), def({ T, T, T, T }), allDef(true), allCont(true)
{
	assert(inf <= sup);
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

Interval Interval::Empty()
{
	return { _mm256_setzero_pd(), _mm256_setzero_pd(), 0, { F, F, F, F }, false, false };
}

size_t Interval::Num() const
{
	return intNum;
}

bool Interval::Continuous() const
{
	return allCont;
}

Interval::Interval()
	: intNum(0) {}

Interval::Interval(double inf, double sup, Trinary def)
	: infs(PACK(inf, 0, 0, 0)), sups(PACK(sup, 0, 0, 0)), intNum(1),
	def{ def, T, T, T }, allDef(true), allCont(true) {}

Interval::Interval(__m256d infs_, __m256d sups_, size_t intNum_)
	: infs(infs_), sups(sups_), intNum(intNum_) {}

Interval::Interval(__m256d infs_, __m256d sups_, size_t intNum_, std::array<Trinary, 4> def_, bool allDef_, bool allCont_)
	: infs(infs_), sups(sups_), intNum(intNum_), def(def_), allDef(allDef_), allCont(allCont_) {}

} // End namespace hotia