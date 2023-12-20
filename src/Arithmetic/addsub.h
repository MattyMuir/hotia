#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval operator+(const Interval& a, const Interval& b);
Interval operator-(const Interval& a, const Interval& b);

} // End namespace hotia