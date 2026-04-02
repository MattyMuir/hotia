#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

/// Reduces x and y so that the pairwise total is <= 8
void PreReduction(Interval& x, Interval& y);

/// Reduces an interval of size 3 -> 2
void ThreeReduce(__m256d& infs, __m256d& sups, std::array<Trinary, 4>& def);

/// Reduces an interval of size 4 -> 3
void FourReduce(__m256d& infs, __m256d& sups, std::array<Trinary, 4>& def);

} // End namespace hotia