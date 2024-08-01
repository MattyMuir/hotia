#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval lambertw(const Interval& branch, const Interval& x);
Interval lambertw(double branch, const Interval& x);

} // End namespace hotia