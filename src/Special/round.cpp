#include "round.h"

#include "rounding.h"

namespace hotia
{

struct RoundSimd
{
	__m256d operator()(__m256d x)
	{
		__m256d signMask = _mm256_set1_pd(-0.0);
		__m256d signs = _mm256_and_pd(x, signMask);
		__m256d dels = _mm256_set1_pd(0.49999999999999994);
		dels = _mm256_or_pd(dels, signs);
		x = _mm256_add_pd(x, dels);
		return _mm256_round_pd(x, (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC));
	}
};

Interval round(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(round, x);
	return DoRound<RoundSimd>(x);
}

} // End namespace hotia