#pragma once
#include "../Interval/Interval.h"
#include "../PackArray/PackArray.h"

namespace hotia
{

hotia::Interval Reduce(const __m256d* infs, const __m256d* sups,
	const Trinary* def, const Trinary* cont, size_t num);

} // End namespace hotia