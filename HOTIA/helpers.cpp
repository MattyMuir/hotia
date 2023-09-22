#include "helpers.h"

#include <cmath>
#include <limits>

namespace hotia
{
    static constexpr double Inf = std::numeric_limits<double>::infinity();

    double prev(double x)
    {
        return (x == Inf) ? Inf : std::nextafter(x, -Inf);
    }

    double next(double x)
    {
        return (x == -Inf) ? -Inf : std::nextafter(x, Inf);
    }
}