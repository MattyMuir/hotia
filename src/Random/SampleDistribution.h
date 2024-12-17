#pragma once
#include <array>

#include "../Interval/Interval.h"
#include "../Utility/extract.h"

namespace hotia
{

// Distribution used to sample values from a parent interval
// Favors endpoints
template <template<typename> class DistTy>
class SampleDistribution
{
public:
	SampleDistribution(const Interval& parent)
	{
		numDists = 0;
		for (size_t i = 0; i < parent.intNum; i++)
		{
			if (parent.def[i] == F)
				continue;

			dists[numDists++] = { EXTRACT(parent.infs, i), EXTRACT(parent.sups, i), true };
		}
	}

	template <typename Engine>
	double operator()(Engine& eng)
	{
		return dists[eng() % numDists](eng);
	}

protected:
	size_t numDists;
	std::array<DistTy<double>, 4> dists;
};

} // End namespace hotia