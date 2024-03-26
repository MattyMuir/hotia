#pragma once
#include <random>

#include "../Interval/Interval.h"

namespace hotia
{

Trinary RandomTrinary();

template <typename DistType>
Interval Random(size_t num, DistType dist)
{
	static std::mt19937_64 gen{ std::random_device{}() };

	double aMem[4];
	double bMem[4];

	for (size_t i = 0; i < num; i++)
	{
		aMem[i] = dist(gen);
		bMem[i] = dist(gen);
	}

	__m256d a = _mm256_loadu_pd(aMem);
	__m256d b = _mm256_loadu_pd(bMem);

	Interval ret;
	ret.infs = _mm256_min_pd(a, b);
	ret.sups = _mm256_max_pd(a, b);
	ret.intNum = num;
	ret.allDef = gen() & 1;
	ret.allCont = (num < 2) && (gen() & 1);

	for (size_t i = 0; i < num; i++)
	{
		ret.def[i] = RandomTrinary();
	}

	return ret;
}

} // End namespace hotia