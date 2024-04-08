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

template <uint64_t Lower, uint64_t Upper>
std::array<Trinary, 4> WithinDomain(__m256d infs, __m256d sups, __m256d* infOverLower_ = nullptr, __m256d* supSubUpper_ = nullptr)
{
    static constexpr double lower = std::bit_cast<double>(Lower);
    static constexpr double upper = std::bit_cast<double>(Upper);

    __m256d lowerPack = _mm256_set1_pd(lower);
    __m256d upperPack = _mm256_set1_pd(upper);

    __m256d infOverLower = _mm256_cmp_pd(infs, lowerPack, GREATER_EQUAL);
    __m256d infSubUpper = _mm256_cmp_pd(infs, upperPack, LESS_EQUAL);
    __m256d supOverLower = _mm256_cmp_pd(sups, lowerPack, GREATER_EQUAL);
    __m256d supSubUpper = _mm256_cmp_pd(sups, upperPack, LESS_EQUAL);

    __m256d defSups = _mm256_and_pd(infSubUpper, supOverLower);
    __m256d defInfs = _mm256_and_pd(infOverLower, supSubUpper);

    if (infOverLower_) *infOverLower_ = infOverLower;
    if (supSubUpper_) *supSubUpper_ = supSubUpper;

    return PackToTrinaries(defInfs, defSups);
}

PackPair IntervalAbove(__m256d infs, __m256d sups, double x);

__m256d IntervalContains(__m256d infs, __m256d sups, double x);

__m256d IntervalEquals(__m256d infs, __m256d sups, double x);

} // End namespace hotia