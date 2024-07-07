#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

Interval Reduce(__m256d* infs, __m256d* sups, const std::array<Trinary, 16>& def, bool allDef, bool allCont, size_t num);

} // End namespace hotia