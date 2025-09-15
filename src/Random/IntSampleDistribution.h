#pragma once
#include <array>

#include "../Interval/Interval.h"
#include "../Utility/extract.h"
#include "../Utility/nudge.h"

namespace hotia
{

// Distribution used to sample values from a parent interval
// Favors endpoints
template <template<typename> class DistTy>
class IntSampleDistribution
{
public:
	IntSampleDistribution(const Interval& parent)
	{
		numDists = 0;
		for (size_t i = 0; i < parent.intNum; i++)
		{
			// Skip fully undefined intervals
			if (parent.def[i] == F) continue;

			double infRound = std::ceil(EXTRACT(parent.infs, i));
			double supRound = std::floor(EXTRACT(parent.sups, i));

			// Skip intervals containing no integers
			if (infRound > supRound) continue;

			double paddedInf = (std::abs(infRound) < (1ULL << 52)) ? Next(infRound - 0.5) : infRound;
			double paddedSup = (std::abs(supRound) < (1ULL << 52)) ? Prev(supRound + 0.5) : supRound;
			dists[numDists++] = { paddedInf, paddedSup, true };
		}
	}

	template <typename Engine>
	double operator()(Engine& eng)
	{
		return std::round(dists[eng() % numDists](eng));
	}

	bool IsEmpty() const
	{
		return numDists == 0;
	}

protected:
	size_t numDists;
	std::array<DistTy<double>, 4> dists;
};

} // End namespace hotia