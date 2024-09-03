#pragma once
#include <vector>
#include <random>

#include "../Interval/Interval.h"
#include "../Reduction/simdsort.h"

namespace hotia
{

template<typename T>
concept RandomNumberDistribution = requires(T dist, std::mt19937 gen) {
	{ dist(gen) } -> std::convertible_to<typename T::result_type>;
};

Trinary RandomTrinary();
Trinary RandomTruthyTrinary();
double RandomDoubleFull(); // Returns a random double in the range [-infinity, infinity]
double RandomDoubleSpecial(double inf, double sup, const std::vector<double>& special);
Interval RandomSpecial(size_t maxNum, double inf, double sup, const std::vector<double>& special);
double RandomFromRange(double inf, double sup);
double RandomFromRangeExp(double inf, double sup);
double RandomSample(const hotia::Interval& x);

template <typename DistType>
Interval Random(size_t num, DistType dist)
{
	static std::mt19937_64 gen{ std::random_device{}() };

	// Generate random values
	double aMem[4], bMem[4];
	for (size_t i = 0; i < num; i++)
	{
		aMem[i] = dist(gen);
		bMem[i] = dist(gen);
	}

	// Calculate newInfs and newSups
	__m256d a = _mm256_loadu_pd(aMem);
	__m256d b = _mm256_loadu_pd(bMem);
	__m256d newInfs = _mm256_min_pd(a, b);
	__m256d newSups = _mm256_max_pd(a, b);

	// Generate properties
	std::array<Trinary, 4> newDef;
	for (size_t i = 0; i < num; i++)
		newDef[i] = RandomTrinary();

	bool couldBeAllDef = true;
	for (size_t i = 0; i < num; i++)
		if (newDef[i] != T) couldBeAllDef = false;

	bool newAllDef = couldBeAllDef && (gen() & 1);
	bool newAllCont = (num < 2) && (gen() & 1);

	return Interval{ newInfs, newSups, num, newDef, newAllDef, newAllCont };
}

template <typename DistType>
Interval RandomClean(size_t num, DistType dist)
{
	static std::mt19937_64 gen{ std::random_device{}() };

	// Generate num * 2 random values
	double vals[8];
	for (size_t i = 0; i < num * 2; i++)
		vals[i] = dist(gen);

	// Sort values
	__m256d valsPacks[2], sorted[2];
	valsPacks[0] = _mm256_loadu_pd(vals);
	valsPacks[1] = _mm256_loadu_pd(vals + 4);
	SimdSort(sorted, valsPacks, num * 2);

	// Split into infs and sups
	double sortedMem[8];
	_mm256_storeu_pd(sortedMem, sorted[0]);
	_mm256_storeu_pd(sortedMem + 4, sorted[1]);

	double newInfsMem[4], newSupsMem[4];
	for (size_t i = 0; i < num; i++)
	{
		newInfsMem[i] = sortedMem[i * 2];
		newSupsMem[i] = sortedMem[i * 2 + 1];
	}

	__m256d newInfs = _mm256_loadu_pd(newInfsMem);
	__m256d newSups = _mm256_loadu_pd(newSupsMem);

	// Generate properties
	std::array<Trinary, 4> newDef;
	for (size_t i = 0; i < num; i++)
		newDef[i] = RandomTruthyTrinary();

	bool newAllDef = gen() & 1;
	bool newAllCont = (num < 2) && (gen() & 1);

	return Interval{ newInfs, newSups, num, newDef, newAllDef, newAllCont };
}

auto ChooseRandom(const auto& arr)
{
	static std::mt19937_64 gen{ std::random_device{}() };
	std::uniform_int_distribution<size_t> idx{ 0, arr.size() - 1 };

	return arr[idx(gen)];
}

} // End namespace hotia