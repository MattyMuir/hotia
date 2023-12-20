#pragma once
#include <array>
#include <immintrin.h>

#include "../PackArray/PackArray.h"

namespace hotia
{

double ExtractFromArray(const __m256d* arr, size_t idx);
double ExtractFromArray(const PackArray<4>& arr, size_t idx);

} // End namespace hotia