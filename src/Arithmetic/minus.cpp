#include "minus.h"

#include "../Utility/macros.h"

namespace hotia
{

Interval operator-(const Interval& x)
{
	return minus(x);
}

Interval minus(const Interval& x)
{
	HANDLE_EMPTY(x);

	__m256d zero = _mm256_setzero_pd();
	__m256d newInfs = _mm256_sub_pd(zero, x.sups);
	__m256d newSups = _mm256_sub_pd(zero, x.infs);

	return { newInfs, newSups, x.intNum, x.def, x.allDef, x.allCont };
}

} // End namespace hotia