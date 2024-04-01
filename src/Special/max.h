#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval max(const Interval& a, const Interval& b);
Interval max(const Interval& a, double d);
Interval max(double d, const Interval& a);

} // End namespace hotia