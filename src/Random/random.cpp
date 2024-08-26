#include "random.h"

#include "../Utility/unreachable.h"

namespace hotia
{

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

static constexpr double MaxExp = 709.782712893384; // Largest value such that exp(MaxExp) is finite
static constexpr double MinExp = -744.0346068132731; // Smallest value such that exp(MinExp) > 0

// Returns a random double in the range [-infinity, infinity]
static double RandomDoubleFull()
{
	// Constants
	static constexpr double Infinity = std::numeric_limits<double>::infinity();

	// Declare generators
	static std::mt19937_64 gen{ std::random_device{}() };
	static std::uniform_real_distribution<double> dist{ MinExp, MaxExp };

	// Return -inf and inf 5% of the time respectively
	uint64_t branch = gen();
	if (branch < gen.max() * 0.05f)
		return -Infinity;
	if (branch < gen.max() * 0.1f)
		return Infinity;

	return std::exp(dist(gen));
}

static double RandomDoubleSpecial(std::vector<double>& special)
{
	// Declare generators
	static std::mt19937_64 gen{ std::random_device{}() };

	// Return a special value 20% of the time
	uint64_t branch = gen();
	if (branch < gen.max() * 0.2f)
		return ChooseRandom(special);

	return RandomDoubleFull();
}

Interval Random(size_t maxNum, std::vector<double>& special)
{
	// Constants
	static constexpr double Infinity = std::numeric_limits<double>::infinity();

	// Declare generators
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
		double val0 = RandomDoubleSpecial(special);
		double val1 = RandomDoubleSpecial(special);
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

} // End namespace hotia