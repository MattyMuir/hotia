#pragma once
#include <vector>
#include <array>
#include <immintrin.h>

#include "../Interval/Interval.h"
#include "../Trinary/Trinary.h"

namespace hotia
{

struct ReductionSet
{
	__m256d infs[4], sups[4];
	size_t intNum;
	std::array<Trinary, 16> def, cont;
};

ReductionSet RandomSet();
std::vector<SingleInterval> SetToVector(const ReductionSet& set);

} // End namespace hotia