#include "../Interval/Interval.h"

namespace hotia
{

struct TrinaryHasher
{
	size_t operator()(Trinary t) const;
};

struct SingleIntervalHasher
{
	size_t operator()(const SingleInterval& interval) const;
};

struct IntervalHasher
{
	size_t operator()(const hotia::Interval& interval) const;
};

} // End namespace hotia