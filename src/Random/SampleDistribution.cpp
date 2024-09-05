#include "SampleDistribution.h"

#include "../Utility/extract.h"

namespace hotia
{

SampleDistribution::SampleDistribution(const Interval& parent)
{
	numDists = 0;
	for (size_t i = 0; i < parent.intNum; i++)
	{
		if (parent.def[i] == F)
			continue;

		dists[numDists++] = { EXTRACT(parent.infs, i), EXTRACT(parent.sups, i), true };
	}
}

} // End namespace hotia