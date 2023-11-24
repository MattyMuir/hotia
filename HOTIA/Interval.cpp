#include "Interval.h"

#include <cassert>

#include "macros.h"

namespace hotia
{

Interval::Interval(double x)
	: infs(PACK(x, 0, 0, 0)), sups(PACK(x, 0, 0, 0)), intNum(1) {}

Interval::Interval(double inf, double sup)
	: infs(PACK(inf, 0, 0, 0)), sups(PACK(sup, 0, 0, 0)), intNum(1)
{
	assert(inf <= sup);
}

Interval::Interval(const std::vector<std::pair<double, double>>& intervals)
	: intNum(intervals.size())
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

Interval::Interval()
	: intNum(0) {}

Interval::Interval(double inf, double sup, Trinary def, Trinary cont)
	: infs(PACK(inf, 0, 0, 0)), sups(PACK(sup, 0, 0, 0)), intNum(1),
	def{ def, true, true, true }, cont{ cont, true, true, true } {}

} // End namespace hotia