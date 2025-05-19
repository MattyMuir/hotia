#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval gcd(double a, const Interval& b);
Interval gcd(const Interval& a, double b);
Interval gcd(const Interval& a, const Interval& b);

} // End namespace hotia