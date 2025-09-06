#pragma once
#include <array>

#include <immintrin.h>

#include "../Interval/Interval.h"
#include "../Trinary/Trinary.h"

namespace hotia
{

std::array<Trinary, 4> CompressTrinaries(std::array<Trinary, 4> x, uint32_t mask);
void CompressInterval(__m256d* newInfs, __m256d* newSups, std::array<Trinary, 4>* newDef, __m256d infs, __m256d sups, std::array<Trinary, 4> def, uint32_t mask);
Interval CompressInterval(const Interval& x, __m256d mask);

} // End namespace hotia