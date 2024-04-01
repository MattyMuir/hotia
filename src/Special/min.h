#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval min(const Interval& a, const Interval& b);
Interval min(const Interval& a, double d);
Interval min(double d, const Interval& a);

} // End namespace hotia