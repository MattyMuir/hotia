#include "recip.h"

namespace hotia
{

static inline bool IsSplitting(double inf, double sup)
{
	return (inf > 0) != (sup > 0);
}

Interval Reciprocal(const Interval& x)
{
	double infs[8], sups[8];

	for (size_t i = 0; i < 4; i++)
	{

	}
}

} // End namespace hotia