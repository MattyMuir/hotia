#pragma once
#include <array>
#include <bit>

#include <immintrin.h>

#include "../Trinary/Trinary.h"
#include "../Utility/macros.h"
#include "../Utility/PackPair.h"

namespace hotia
{

std::array<Trinary, 4> PackToTrinaries(__m256d infs, __m256d sups);
PackPair IntervalAbove(__m256d infs, __m256d sups, double x);
PackPair IntervalAboveOrEq(__m256d infs, __m256d sups, double x);
__m256d IntervalContains(__m256d infs, __m256d sups, double x);
__m256d IntervalEquals(__m256d infs, __m256d sups, double x);
PackPair IntervalOverlaps(__m256d infs, __m256d sups, double lower, double upper);
PackPair IntervalOverlapsEq(__m256d infs, __m256d sups, double lower, double upper);

} // End namespace hotia