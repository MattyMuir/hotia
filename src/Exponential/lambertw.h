#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval LambertW0(const Interval& x);
Interval LambertWM1(const Interval& x);
Interval lambertw(const Interval& branch, const Interval& x);
Interval lambertw(double branch, const Interval& x);
Interval lambertw(const Interval& branch, double x);

} // End namespace hotia