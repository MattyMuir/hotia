#pragma once
#include <cstdint>
#include <array>
#include <immintrin.h>

#include "../Trinary/Trinary.h"

namespace hotia
{

__m256d ContainerMask(size_t num);
uint32_t BitmaskToBytemask(uint32_t mask);

double HMin(__m256d p);
double HMin(__m256d p, size_t num);
double HMax(__m256d p);
double HMax(__m256d p, size_t num);
double HSum(__m256d p);
double HSum(__m256d p, size_t num);
uint8_t HAnd(uint32_t p);
uint8_t HOr(uint32_t p);
Trinary HAndOr(uint32_t p);
Trinary HAndOr(std::array<Trinary, 4> p, uint32_t mask);
Trinary HAndOr(std::array<Trinary, 4> p, __m256d mask);

} // End namespace hotia