#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval erf(const Interval& x);
Interval erfc(const Interval& x);

} // End namespace hotia