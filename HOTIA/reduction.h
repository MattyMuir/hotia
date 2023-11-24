#pragma once
#include "Interval.h"

namespace hotia
{

hotia::Interval Reduce(const std::array<__m256d, 4>& infs, const std::array<__m256d, 4>& sups,
	const Trinary* def, const Trinary* cont, size_t num);

} // End namespace hotia