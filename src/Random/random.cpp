#include "random.h"

#include <cmath>

#include "ReciprocalDistribution.h"
#include "../Utility/unreachable.h"
#include "../Utility/extract.h"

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

} // End namespace hotia