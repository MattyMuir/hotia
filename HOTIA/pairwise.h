#pragma once
#include <array>
#include <immintrin.h>

#include "macros.h"

namespace hotia
{

template <template<typename> typename Op>
std::array<__m256d, 4> PairwiseCombine(__m256d a, __m256d b, size_t aNum, size_t bNum)
{
    // Store to memory
    STORE(a);
    STORE(b);

    // Combine pairwise
    double retMem[16];
    size_t storeIdx = 0;
    for (size_t aIdx = 0; aIdx < aNum; aIdx++)
        for (size_t bIdx = 0; bIdx < bNum; bIdx++)
            retMem[storeIdx++] = Op<double>{}(aMem[aIdx], bMem[bIdx]);

    // Load from memory
    std::array<__m256d, 4> ret;
    for (size_t pi = 0; pi < 4; pi++) ret[pi] = _mm256_loadu_pd(retMem + pi * 4);
    return ret;
}

} // End namespace hotia