// Adapted from https://people.sc.fsu.edu/~jburkardt/cpp_src/toms743/toms743.html
// Barry, D. & Culligan, Patricia & Barry, S.. (1995). Real values of the W-function. ACM Transactions on Mathematical Software. 21. 10.1145/203082.203084. 

#include "lambertw.h"

#include "../Utility/macros.h"

namespace hotia
{

Interval lambertw(int64_t branch, const Interval& x)
{
	HANDLE_EMPTY(x);

	static constexpr double em = -0.36787944117144233;
	static constexpr double em9 = -0.00012340980408667956;
	static constexpr double c13 = 0.3333333333333333;
    static constexpr double c23 = 0.6666666666666666;
    static constexpr double em2 = -5.43656365691809;
    static constexpr double d12 = 5.43656365691809;
    static constexpr double tb = 2.220446049250313e-16;
    static constexpr double x0 = 0.001230391650287962;
    static constexpr double x1 = -0.36766871970031223;
    static constexpr double an3 = 2.6666666666666665;
    static constexpr double an4 = 1.6265060240963856;
    static constexpr double an5 = 4.256410256410256;
    static constexpr double an6 = 0.8923640462102;
    static constexpr double s2 = 1.4142135623730951;
    static constexpr double s21 = -0.1715728752538099;
    static constexpr double s22 = -0.24264068711928516;
    static constexpr double s23 = -0.585786437626905;
}

} // End namespace hotia