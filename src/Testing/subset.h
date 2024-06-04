#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval Union(const Interval& a, const Interval& b);
bool IsSubset(const Interval& parent, const Interval& child);
Interval ToSingle(const Interval& x);

} // End namespace hotia