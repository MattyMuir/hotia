#include "../Trinary/Trinary.h"
#include "../Interval/Interval.h"

namespace hotia
{

Trinary operator==(const Interval& a, double d);
Trinary operator!=(const Interval& a, double d);

bool operator==(const SingleInterval& a, const SingleInterval& b);
bool EqualRepresentation(const Interval& a, const Interval& b);

} // End namespace hotia