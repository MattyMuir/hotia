#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval log(const Interval& b, const Interval& x);
Interval log(double b, const Interval& x);
Interval log(const Interval& b, double x);

} // End namespace hotia