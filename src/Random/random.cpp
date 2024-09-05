#include "random.h"

#include <cmath>

#include "ReciprocalDistribution.h"
#include "../Utility/unreachable.h"
#include "../Utility/extract.h"

namespace hotia
{

static constexpr float GenMax = (float)std::mt19937_64::max();
static constexpr double MaxExp = 709.782712893384; // Largest value such that exp(MaxExp) is finite
static constexpr double MinExp = -744.0346068132731; // Smallest value such that exp(MinExp) > 0
static constexpr double Infinity = std::numeric_limits<double>::infinity();

Trinary RandomTrinary()
{
	static std::mt19937_64 gen{ std::random_device{}() };
	static std::uniform_int_distribution<size_t> threeDist{ 0, 2 };

	switch (threeDist(gen))
	{
	case 0: return F;
	case 1: return TF;
	case 2: return T;
	default: unreachable;
	}
}

Trinary RandomTruthyTrinary()
{
	static std::mt19937_64 gen{ std::random_device{}() };

	return (gen() & 1) ? TF : T;
}

double RandomDoubleFull()
{

	// Declare generator
	static std::mt19937_64 gen{ std::random_device{}() };
	static std::uniform_real_distribution<double> dist{ MinExp, MaxExp };

	// Return -inf and inf 5% of the time respectively
	uint64_t branch = gen();
	if (branch < (uint64_t)(GenMax * 0.05f))
		return -Infinity;
	if (branch < (uint64_t)(GenMax * 0.1f))
		return Infinity;

	double val = std::exp(dist(gen));

	return gen() & 1 ? -val : val;
}

double RandomDoubleSpecial(double inf, double sup, const std::vector<double>& special)
{
	// Declare generators
	static std::mt19937_64 gen{ std::random_device{}() };

	// Return a special value 20% of the time
	uint64_t branch = gen();
	if (branch < (uint64_t)(GenMax * 0.2f))
		return ChooseRandom(special);

	return RandomFromRangeExp(inf, sup);
}

Interval RandomSpecial(size_t maxNum, double inf, double sup, const std::vector<double>& special)
{
	// Declare generator
	static std::mt19937_64 gen{ std::random_device{}() };

	// Choose random number of intervals
	size_t intNum = gen() % maxNum + 1;

	// Loop over each interval
	bool allDef = gen() % 2;
	bool allCont = (intNum <= 1) && (gen() % 2);
	double infs[4], sups[4];
	std::array<Trinary, 4> def;
	for (size_t i = 0; i < intNum; i++)
	{
		// Generate random endpoints
		double val0 = RandomDoubleSpecial(inf, sup, special);
		double val1 = RandomDoubleSpecial(inf, sup, special);
		double inf = std::min(val0, val1);
		double sup = std::max(val0, val1);

		// Remove infinity point intervals
		if (inf == Infinity)
			inf = std::numeric_limits<double>::max();
		if (sup == -Infinity)
			sup = std::numeric_limits<double>::lowest();

		// Generate random def
		Trinary newDef = hotia::RandomTrinary();
		if (newDef != T)
			allDef = false;

		// Write to array
		infs[i] = inf;
		sups[i] = sup;
		def[i] = newDef;
	}

	return hotia::Interval{ _mm256_loadu_pd(infs), _mm256_loadu_pd(sups), intNum, def, allDef, allCont };
}

double RandomFromRange(double inf, double sup)
{
	// Constants
	static constexpr double Lowest = std::numeric_limits<double>::lowest();
	static constexpr double Highest = std::numeric_limits<double>::max();

	// Declare generator
	static std::mt19937_64 gen{ std::random_device{}() };

	// Construct distribution
	double distInf = (inf == -Infinity) ? Lowest : inf;
	double distSup = (sup == Infinity) ? Highest : sup;
	if (0 > distInf && distSup > distInf + Highest)
		distSup = distInf + Highest;
	std::uniform_real_distribution<double> dist{ distInf, distSup };

	// Return endpoints 5% of the time respectively
	uint64_t branch = gen();
	if (branch < (uint64_t)(GenMax * 0.05f))
		return inf;
	if (branch > (uint64_t)(GenMax * 0.95f))
		return sup;

	return dist(gen);
}

static double SanitizeEndpoint(double endpoint)
{
	endpoint = std::abs(endpoint);

	if (endpoint == 0)
		return std::numeric_limits<double>::denorm_min();
	if (endpoint == Infinity)
		return std::numeric_limits<double>::max();

	return endpoint;
}

double RandomFromRangeExp(double inf, double sup)
{
	enum RangeType : uint8_t { JustNeg, PosNeg, JustPos };

	// Declare generator
	static std::mt19937_64 gen{ std::random_device{}() };

	// Work out range type
	RangeType rangeType;
	if (inf < 0 && sup > 0)
		rangeType = PosNeg;
	else if (inf < 0)
		rangeType = JustNeg;
	else if (sup > 0)
		rangeType = JustPos;
	else
		return 0.0;

	// Return endpoints 5% of the time respectively
	uint64_t branch = gen();
	if (branch < (uint64_t)(GenMax * 0.05f))
		return inf;
	if (branch > (uint64_t)(GenMax * 0.95f))
		return sup;

	switch (rangeType)
	{
	case JustNeg:
	{
		ReciprocalDistribution dist{ SanitizeEndpoint(sup), SanitizeEndpoint(inf) };
		return -dist(gen);
	}
	case PosNeg:
	{
		if (branch % 2)
		{
			// Return negative value
			ReciprocalDistribution dist{ std::numeric_limits<double>::denorm_min(), SanitizeEndpoint(inf)};
			return -dist(gen);
		}

		// Return positive value
		ReciprocalDistribution dist{ std::numeric_limits<double>::denorm_min(), SanitizeEndpoint(sup)};
		return dist(gen);
	}
	case JustPos:
	{
		ReciprocalDistribution dist{ SanitizeEndpoint(inf), SanitizeEndpoint(sup) };
		return dist(gen);
	}
	}
}

double RandomSample(const hotia::Interval& x)
{
	// Declare generator
	static std::mt19937_64 gen{ std::random_device{}() };

	if (x.intNum == 0)
		throw; // Cannot sample point from empty interval

	// Find non-F intervals
	static std::vector<size_t> nonFalse(4);
	nonFalse.clear();
	for (size_t i = 0; i < x.intNum; i++)
		if (x.def[i] != F)
			nonFalse.push_back(i);

	if (nonFalse.empty())
		throw;

	// Choose random sub-interval
	size_t intIdx = nonFalse[gen() % nonFalse.size()];
	double inf = EXTRACT(x.infs, intIdx);
	double sup = EXTRACT(x.sups, intIdx);

	return RandomFromRangeExp(inf, sup);
}

} // End namespace hotia