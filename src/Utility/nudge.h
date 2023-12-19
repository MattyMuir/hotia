#pragma once
#include <immintrin.h>

namespace hotia
{

__m256d IsFinite(__m256d x);
__m256d Next(__m256d x);
__m256d Prev(__m256d x);

} // End namespace hotia