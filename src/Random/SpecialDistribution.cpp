#include "SpecialDistribution.h"

namespace hotia
{

SpecialDistribution::SpecialDistribution(double min, double max, const std::vector<double>& special_)
	: special(special_), dist(min, max, true) {}

} // End namespace hotia