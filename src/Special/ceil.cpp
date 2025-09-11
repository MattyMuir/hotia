#include "ceil.h"

#include "rounding.h"

namespace hotia
{

struct CeilSimd
{
	__m256d operator()(__m256d x)
	{
		return _mm256_ceil_pd(x);
	}
};

Interval ceil(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(ceil, x);
	return DoRound<CeilSimd>(x);
}

} // End namespace hotia