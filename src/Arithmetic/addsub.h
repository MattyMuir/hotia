#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval operator+(const Interval& a, const Interval& b);
Interval operator-(const Interval& a, const Interval& b);
Interval add(const Interval& a, const Interval& b);
Interval add1(const Interval& a, const Interval& b);
Interval sub(const Interval& a, const Interval& b);
Interval sub1(const Interval& a, const Interval& b);

// Scalar
Interval operator+(const Interval& a, double d);
Interval operator+(double d, const Interval& a);
Interval operator-(const Interval& a, double d);
Interval operator-(double d, const Interval& a);
Interval add(const Interval& a, double d);
Interval add(double d, const Interval& a);
Interval sub(const Interval& a, double d);
Interval sub(double d, const Interval& a);

} // End namespace hotia