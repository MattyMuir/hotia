#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval LogImpl(const Interval& x, bool nudge = true);
Interval log(const Interval& x);

} // End namespace hotia