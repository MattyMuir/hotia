#pragma once
#include "../Interval/Interval.h"

namespace hotia
{

namespace intdbl
{

static constexpr double Infinity = std::numeric_limits<double>::infinity();
static constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

Interval add(double a, double b);
Interval sub(double a, double b);
Interval mul(double a, double b);
Interval div(double a, double b);
Interval plus(double x);
Interval minus(double x);

Interval sin(double x);
Interval cos(double x);
Interval tan(double x);
Interval asin(double x);
Interval acos(double x);
Interval atan(double x);
Interval atan2(double x, double y);
Interval sinh(double x);
Interval cosh(double x);
Interval tanh(double x);
Interval asinh(double x);
Interval acosh(double x);
Interval atanh(double x);

Interval sqrt(double x);
Interval exp(double x);
Interval log(double x);
Interval log2(double x);
Interval log10(double x);
Interval log(double b, double x);
Interval pow(double a, double b);
Interval LambertW0(double x);
Interval LambertWm1(double x);
Interval lambertw(double branch, double x);

Interval abs(double x);
Interval sign(double x);
Interval round(double x);
Interval floor(double x);
Interval ceil(double x);
Interval trunc(double x);
Interval gamma(double x);
Interval factorial(double x);
Interval min(double x, double y);
Interval max(double x, double y);
Interval erf(double x);
Interval erfc(double x);
Interval gcd(double x, double y);
Interval mod(double x, double y);

}

namespace dbldbl
{

static constexpr double Infinity = std::numeric_limits<double>::infinity();
static constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

double add(double a, double b);
double sub(double a, double b);
double mul(double a, double b);
double div(double a, double b);
double plus(double x);
double minus(double x);

double sin(double x);
double cos(double x);
double tan(double x);
double asin(double x);
double acos(double x);
double atan(double x);
double atan2(double x, double y);
double sinh(double x);
double cosh(double x);
double tanh(double x);
double asinh(double x);
double acosh(double x);
double atanh(double x);

double sqrt(double x);
double exp(double x);
double log(double x);
double log2(double x);
double log10(double x);
double log(double b, double x);
double pow(double a, double b);
double LambertW0(double x);
double LambertWm1(double x);
double lambertw(double branch, double x);

double abs(double x);
double sign(double x);
double round(double x);
double floor(double x);
double ceil(double x);
double trunc(double x);
double gamma(double x);
double factorial(double x);
double min(double x, double y);
double max(double x, double y);
double erf(double x);
double erfc(double x);
double gcd(double x, double y);
double mod(double x, double y);

}

} // End namespace hotia