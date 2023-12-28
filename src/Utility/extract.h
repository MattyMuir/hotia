#pragma once
#include <array>
#include <immintrin.h>

#include "../PackArray/PackArray.h"

#ifdef __clang__
#define EXTRACT(pack, idx) pack[idx]
#else
#define EXTRACT(pack, idx) pack.m256d_f64[idx]
#endif

namespace hotia
{

double ExtractFromArray(const __m256d* arr, size_t idx);
double ExtractFromArray(const PackArray<4>& arr, size_t idx);

} // End namespace hotia