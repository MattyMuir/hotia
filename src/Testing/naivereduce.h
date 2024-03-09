#pragma once
#include <vector>

#include "../Interval/Interval.h"

namespace hotia
{

Interval NaiveReduce(const std::vector<SingleInterval>& intervals, bool allDef, bool allCont);

} // End namespace hotia