#pragma once
#include <random>

#include "Interval.h"

namespace hotia
{

template <typename DistType = std::uniform_real_distribution<double>>
Interval Random(size_t num, DistType dist = std::uniform_real_distribution<double>{ 0.0, 1.0 })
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

	__m256d infs = _mm256_min_pd(a, b);
	__m256d sups = _mm256_max_pd(a, b);

	return { infs, sups, num };
}

} // End namespace hotia