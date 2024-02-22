#pragma once
#include "../Interval/Interval.h"
#include "../PackArray/PackArray.h"

namespace hotia
{

Interval Reduce(__m256d* infs, __m256d* sups,
	const Trinary* def, const Trinary* cont, size_t num);

} // End namespace hotia