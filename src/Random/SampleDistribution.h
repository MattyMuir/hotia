#pragma once
#include <array>

#include "../Interval/Interval.h"
#include "ReciprocalDistributionEx.h"

namespace hotia
{

// Distribution used to sample values from a parent interval
// Favors endpoints
class SampleDistribution
{
public:
	SampleDistribution(const Interval& parent);

	template <typename Engine>
	double operator()(Engine& eng)
	{
		return dists[eng() % numDists](eng);
	}

protected:
	size_t numDists;
	std::array<ReciprocalDistributionEx, 4> dists;
};

} // End namespace hotia