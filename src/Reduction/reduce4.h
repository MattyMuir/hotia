#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval Reduce4(__m256d infs, __m256d sups, std::array<Trinary, 4> def, bool allDef, bool allCont, size_t num);

} // End namespace hotia