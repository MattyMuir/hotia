#pragma once
#include <array>
#include <immintrin.h>

namespace hotia
{

std::array<__m256d, 4> SimdSort(const std::array<__m256d, 4>& arr, size_t num);

std::array<__m256d, 4> Sort2(const std::array<__m256d, 4>& arr);
std::array<__m256d, 4> Sort3(const std::array<__m256d, 4>& arr);
std::array<__m256d, 4> Sort4(const std::array<__m256d, 4>& arr);
std::array<__m256d, 4> Sort6(const std::array<__m256d, 4>& arr);
std::array<__m256d, 4> Sort8(const std::array<__m256d, 4>& arr);
std::array<__m256d, 4> Sort9(const std::array<__m256d, 4>& arr);
std::array<__m256d, 4> Sort12(const std::array<__m256d, 4>& arr);
std::array<__m256d, 4> Sort16(const std::array<__m256d, 4>& arr);

} // End namespace hotia