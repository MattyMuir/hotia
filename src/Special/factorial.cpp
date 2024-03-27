#include "factorial.h"

#include "gamma.h"

namespace hotia
{

Interval factorial(const Interval& x)
{
	return gamma(x + 1.0);
}

} // End namespace hotia