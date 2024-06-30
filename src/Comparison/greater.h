#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Trinary operator>(const Interval& a, double d);
Trinary operator>=(const Interval& a, double d);

} // End namespace hotia