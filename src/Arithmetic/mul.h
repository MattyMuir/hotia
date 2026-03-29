#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval operator*(const Interval& a, const Interval& b);
Interval mul(const Interval& a, const Interval& b);
Interval mul1(const Interval& a, const Interval& b);

// Scalar
Interval operator*(const Interval& a, double d);
Interval operator*(double d, const Interval& a);
Interval mul(const Interval& a, double d);
Interval mul(double d, const Interval& a);

} // End namespace hotia