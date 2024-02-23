#pragma once
#include <vector>

#include "../Interval/Interval.h"

namespace hotia
{

Interval NaiveReduce(const std::vector<SingleInterval>& intervals);

} // End namespace hotia