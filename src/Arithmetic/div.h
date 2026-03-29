#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval operator/(const Interval& a, const Interval& b);
Interval operator/(const Interval& a, double d);
Interval operator/(double d, const Interval& a);
Interval div(const Interval& a, const Interval& b);
Interval div1(const Interval& a, const Interval& b);
Interval div(const Interval& a, double d);
Interval div(double d, const Interval& a);

} // End namespace hotia