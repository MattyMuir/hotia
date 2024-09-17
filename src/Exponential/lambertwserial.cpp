#include "lambertwserial.h"

#include <cmath>
#include <limits>

#include <MuirLambertW.h>

#include "../Utility/constants.h"

namespace hotia
{

static constexpr double Infinity = std::numeric_limits<double>::infinity();
static constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

double LambertW0(double x)
{
    if (x <= EM_DOWN)
        return NaN;

    return MuirW0(x);
}

double LambertWM1(double x)
{
    if (x <= EM_DOWN || x >= 0)
        return NaN;

    return MuirWm1(x);
}

double lambertw(double branch, double x)
{
    if (round(branch) != branch)
        return NaN;

    if (branch == 0)
        return LambertW0(x);
    if (branch == -1)
        return LambertWM1(x);

    return NaN;
}

} // End namespace hotia