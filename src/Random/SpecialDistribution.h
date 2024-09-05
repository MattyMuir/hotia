#pragma once
#include <vector>

#include "ReciprocalDistributionEx.h"

namespace hotia
{

// Extended reciprocal distribution that occasionally picks values from a list of 'special' values
// Favours endpoints
class SpecialDistribution
{
public:
	SpecialDistribution(double min, double max, const std::vector<double>& special_);

	template <typename Engine>
	double operator()(Engine& eng)
	{
		uint64_t branch = eng();

		// Randomly return special value
		if (branch < (uint64_t)((double)Engine::max() * 0.1))
			return special[branch % special.size()];

		return dist(eng);
	}

protected:
	std::vector<double> special;
	ReciprocalDistributionEx dist;
};

} // End namespace hotia