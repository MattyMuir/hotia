#pragma once
#include "../Interval/Interval.h"
#include "../PackArray/PackArray.h"

namespace hotia
{

Interval Reduce(__m256d* infs, __m256d* sups, const Trinary* def, bool allDef, bool allCont, size_t num);

} // End namespace hotia