#include "div.h"

#include "mul.h"

namespace hotia
{

Interval operator/(const Interval& a, const Interval& b)
{
	hotia::Interval ret = MulImpl(a, Reciprocal(b, false), true);
	return ret;
}

} // End namespace hotia