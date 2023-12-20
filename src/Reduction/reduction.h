#pragma once
#include "../Interval/Interval.h"
#include "../PackArray/PackArray.h"

namespace hotia
{

hotia::Interval Reduce(const PackArray<4>& infs, const PackArray<4>& sups,
	const Trinary* def, const Trinary* cont, size_t num);

} // End namespace hotia