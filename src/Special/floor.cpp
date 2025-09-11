#include "floor.h"

#include "rounding.h"

namespace hotia
{

struct FloorSimd
{
	__m256d operator()(__m256d x)
	{
		return _mm256_floor_pd(x);
	}
};

Interval floor(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(floor, x);
	return DoRound<FloorSimd>(x);
}

} // End namespace hotia