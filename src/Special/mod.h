#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval mod(const Interval& x, const Interval& y);
Interval mod(const Interval& x, double y);
Interval mod(double x, const Interval& y);

} // End namespace hotia