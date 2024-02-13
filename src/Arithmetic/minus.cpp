#include "minus.h"

namespace hotia
{

Interval operator-(const Interval& x)
{
	__m256d zero = _mm256_setzero_pd();
	__m256d newInfs = _mm256_sub_pd(zero, x.infs);
	__m256d newSups = _mm256_sub_pd(zero, x.sups);

	return { newInfs, newSups, x.intNum, x.def, x.cont };
}

} // End namespace hotia