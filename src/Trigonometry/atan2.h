#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval atan2(const Interval& x, const Interval& y);
Interval atan2(double x, const Interval& y);
Interval atan2(const Interval& x, double y);
Interval atan2v2(const Interval& x, const Interval& y);

} // End namespace hotia