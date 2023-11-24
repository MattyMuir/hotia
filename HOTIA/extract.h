#pragma once
#include <array>
#include <immintrin.h>

namespace hotia
{

double ExtractFromArray(const __m256d* arr, size_t idx);
double ExtractFromArray(const std::array<__m256d, 4>& arr, size_t idx);

} // End namespace hotia