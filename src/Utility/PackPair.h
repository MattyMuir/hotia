#pragma once
#include <immintrin.h>

namespace hotia
{

struct PackPair
{
	__m256d inf, sup;
};

} // End namespace hotia