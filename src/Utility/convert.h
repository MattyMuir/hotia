#pragma once
#include <array>
#include <immintrin.h>

#include "../Trinary/Trinary.h"

namespace hotia
{

std::array<Trinary, 4> PackToTrinaries(__m256d infs, __m256d sups);

} // End namespace hotia