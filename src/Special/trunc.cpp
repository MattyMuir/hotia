#include "trunc.h"

#include "rounding.h"

namespace hotia
{

struct TruncSimd
{
	__m256d operator()(__m256d x)
	{
		return _mm256_round_pd(x, _MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC);
	}
};

Interval trunc(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(trunc, x);
	return DoRound<TruncSimd>(x);
}

} // End namespace hotia