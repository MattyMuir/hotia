#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval NegIntPow(const Interval& x, int64_t y);
Interval ZeroPow(const Interval& x);
Interval PosIntPow(const Interval& x, int64_t y);
Interval IntPow(const Interval& x, int64_t y);
Interval pow(const Interval& x, double y);

} // End namespace hotia