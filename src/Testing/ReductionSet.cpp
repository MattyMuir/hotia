#include "ReductionSet.h"

#include <limits>

#include "../Utility/extract.h"
#include "../Random/random.h"

namespace hotia
{

double RandomDouble()
{
	static std::mt19937_64 gen{ std::random_device{}() };
	static std::uniform_real_distribution<double> dist{ -1, 1 };
	

	return dist(gen);
}

std::pair<double, double> RandomPair()
{
	static std::mt19937_64 gen{ std::random_device{}() };
	static std::uniform_real_distribution<float> fDist{ 0.0f, 1.0f };

	// Generate endpoints
	double a = RandomDouble();
	double b = RandomDouble();
	double inf = std::min(a, b);
	double sup = std::max(a, b);

	// Randomly blend in infinities
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	if (fDist(gen) < 0.3f) inf = -Infinity;
	if (fDist(gen) < 0.3f) sup = Infinity;

	return { inf, sup };
}

ReductionSet RandomSet()
{
	static std::mt19937_64 gen{ std::random_device{}() };
	static std::vector<size_t> Sizes{ 1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 16 };

	// Pick random size
	static std::uniform_int_distribution<size_t> sizeDist{ 0, Sizes.size() - 1 };
	size_t intNum = Sizes[sizeDist(gen)];

	// Populate set
	ReductionSet ret;
	ret.intNum = intNum;
	for (size_t i = 0; i < intNum; i++)
	{
		auto [inf, sup] = RandomPair();

		EXTRACT(ret.infs[i / 4], i % 4) = inf;
		EXTRACT(ret.sups[i / 4], i % 4) = sup;

		ret.def[i] = RandomTrinary();
	}

	// Set properties
	ret.allDef = gen() & 1;
	ret.allCont = gen() & 1;

	return ret;
}
std::vector<SingleInterval> SetToVector(const ReductionSet& set)
{
	std::vector<SingleInterval> ret;

	for (size_t i = 0; i < set.intNum; i++)
	{
		double inf = EXTRACT(set.infs[i / 4], i % 4);
		double sup = EXTRACT(set.sups[i / 4], i % 4);
		ret.push_back({ inf, sup, set.def[i] });
	}

	return ret;
}

} // End namespace hotia