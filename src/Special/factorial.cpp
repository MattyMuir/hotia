#include "factorial.h"

#include "gamma.h"
#include "../Arithmetic/arithmetic.h"

namespace hotia
{

Interval factorial(const Interval& x)
{
	return gamma(x + 1.0);
}

} // End namespace hotia