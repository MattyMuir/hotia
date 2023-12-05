#pragma once
#include "Interval.h"
#include "PackArray.h"

namespace hotia
{

hotia::Interval Reduce(const PackArray<4>& infs, const PackArray<4>& sups,
	const Trinary* def, const Trinary* cont, size_t num);

} // End namespace hotia