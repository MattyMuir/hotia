#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval NegPowExp(double x, const Interval& y);
Interval NegOnePowExp(const Interval& y);
Interval ZeroPowExp(const Interval& y);
Interval PosPowExp(double x, const Interval& y);
Interval pow(double x, const Interval& y);

} // End namespace hotia