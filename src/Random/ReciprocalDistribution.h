#pragma once
#include <random>

namespace hotia
{

class ReciprocalDistribution
{
public:
	ReciprocalDistribution(double low_, double high_);

	template <typename Engine>
	double operator()(Engine& eng)
	{
		double val = dist(eng);

		if (val < 0.5)
			return low * std::exp(val * logWidth);

		return high / std::exp((1 - val) * logWidth);
	}

protected:
	double low, high, logWidth;
	std::uniform_real_distribution<double> dist;
};

} // End namespace hotia