#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval MulImpl(const Interval& a, const Interval& b, bool bigNudge);
Interval operator*(const Interval& a, const Interval& b);

} // End namespace hotia