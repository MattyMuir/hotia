#include "Interval.h"

#include <cassert>

#define PACK(a, b, c, d) _mm256_setr_pd(a, b, c, d)

namespace hotia
{

Interval::Interval(double x)
	: infs(PACK(x, 0, 0, 0)), sups(PACK(x, 0, 0, 0)), intNum(1) {}

Interval::Interval(double inf, double sup)
	: infs(PACK(inf, 0, 0, 0)), sups(PACK(sup, 0, 0, 0)), intNum(1)
{
#ifdef _DEBUG
	assert(inf <= sup);
#endif
}

Interval::Interval()
	: intNum(0) {}

Interval::Interval(double inf, double sup, Trinary def, Trinary cont)
	: infs(PACK(inf, 0, 0, 0)), sups(PACK(sup, 0, 0, 0)), intNum(1),
	def{ def, true, true, true }, cont{ cont, true, true, true } {}

} // End namespace hotia