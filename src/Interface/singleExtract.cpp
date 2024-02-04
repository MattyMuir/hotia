#include "../Interval/Interval.h"
#include "../Utility/macros.h"

namespace hotia
{

SingleInterval Interval::operator[](size_t idx) const
{
	STORE(infs);
	STORE(sups);

	return SingleInterval{ infsMem[idx], supsMem[idx], def[idx], cont[idx] };
}

}