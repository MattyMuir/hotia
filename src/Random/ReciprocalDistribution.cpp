#include "ReciprocalDistribution.h"

namespace hotia
{

ReciprocalDistribution::ReciprocalDistribution(double low_, double high_)
	: low(low_), high(high_), dist(0, 1)
{
	int lowExp, highExp;
	std::frexp(low, &lowExp);
	if (std::isfinite(high))
		std::frexp(high, &highExp);
	else
		highExp = 1024;

	if (highExp - lowExp > 10)
		logWidth = std::log(high) - std::log(low);
	else
		logWidth = std::log1p((high - low) / low);
}

} // End namespace hotia