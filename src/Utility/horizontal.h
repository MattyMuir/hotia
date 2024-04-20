#pragma once
#include <immintrin.h>

namespace hotia
{

double HMin(__m256d p);
double HMax(__m256d p);
double HSum(__m256d p);
double HSum(__m256d p, size_t num);


} // End namespace hotia