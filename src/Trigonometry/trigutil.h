#pragma once
#include <cstdint>
#include <immintrin.h>

namespace hotia
{

__m256i Quadrant(__m256d sin, __m256d cos);
__m256i IsQuad(__m256i quads, uint64_t desired);

} // End namespace hotia