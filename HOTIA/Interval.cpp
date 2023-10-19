#include "Interval.h"

#include <cassert>

#include "helpers.h"

namespace hotia
{
Interval::Interval(double x)
	: infs(x, 0, 0, 0), sups(x, 0, 0, 0) {}

Interval::Interval(double inf, double sup)
	: infs(inf, 0, 0, 0), sups(sup, 0, 0, 0)
{
#ifdef _DEBUG
	assert(inf <= sup);
#endif
}

Interval Interval::operator+(const Interval& i) const
{
	if (intNum == 1 && i.intNum == 1)
	{
		double inf = prev(infs[0] + i.infs[0]);
		double sup = next(sups[0] + i.sups[0]);

		ThreeValuedBool def = CombineDefined(defined[0], i.defined[0]);
		ThreeValuedBool cont{ continuous[0].inf && i.continuous[0].inf, true };
		return Interval{ inf, sup, def, cont };
	}
	else
	{
		Interval ret;
		/*
		switch (intNum)
		{
		break; case 1:
		{
			switch (i.intNum)
			{
			//break; case 1: DoAdd<1, 1>(ret, *this, i);
			break; case 2: DoAdd<1, 2>(ret, *this, i);
			break; case 3: DoAdd<1, 3>(ret, *this, i);
			break; case 4: DoAdd<1, 4>(ret, *this, i);
			}
		}
		break; case 2:
		{
			switch (i.intNum)
			{
			break; case 1: DoAdd<2, 1>(ret, *this, i);
			break; case 2: DoAdd<2, 2>(ret, *this, i);
			break; case 3: DoAdd<2, 3>(ret, *this, i);
			break; case 4: DoAdd<2, 4>(ret, *this, i);
			}
		}
		break; case 3:
		{
			switch (i.intNum)
			{
			break; case 1: DoAdd<3, 1>(ret, *this, i);
			break; case 2: DoAdd<3, 2>(ret, *this, i);
			break; case 3: DoAdd<3, 3>(ret, *this, i);
			break; case 4: DoAdd<3, 4>(ret, *this, i);
			}
		}
		break; case 4:
		{
			switch (i.intNum)
			{
			break; case 1: DoAdd<4, 1>(ret, *this, i);
			break; case 2: DoAdd<4, 2>(ret, *this, i);
			break; case 3: DoAdd<4, 3>(ret, *this, i);
			break; case 4: DoAdd<4, 4>(ret, *this, i);
			}
		}
		}
		*/

		uint32_t intNumState = (intNum - 1) + ((i.intNum - 1) << 2);
		switch (intNumState)
		{
		break; case 0b00'00: DoAdd<1, 1>(ret, *this, i);
		break; case 0b00'01: DoAdd<2, 1>(ret, *this, i);
		break; case 0b00'10: DoAdd<3, 1>(ret, *this, i);
		break; case 0b00'11: DoAdd<4, 1>(ret, *this, i);

		break; case 0b01'00: DoAdd<1, 2>(ret, *this, i);
		break; case 0b01'01: DoAdd<2, 2>(ret, *this, i);
		break; case 0b01'10: DoAdd<3, 2>(ret, *this, i);
		break; case 0b01'11: DoAdd<4, 2>(ret, *this, i);

		break; case 0b10'00: DoAdd<1, 3>(ret, *this, i);
		break; case 0b10'01: DoAdd<2, 3>(ret, *this, i);
		break; case 0b10'10: DoAdd<3, 3>(ret, *this, i);
		break; case 0b10'11: DoAdd<4, 3>(ret, *this, i);

		break; case 0b11'00: DoAdd<1, 4>(ret, *this, i);
		break; case 0b11'01: DoAdd<2, 4>(ret, *this, i);
		break; case 0b11'10: DoAdd<3, 4>(ret, *this, i);
		break; case 0b11'11: DoAdd<4, 4>(ret, *this, i);

		break; default: std::unreachable();
		}

		return ret;
	}
}
void Interval::Testing()
{
	Interval a;
	a.infs = { 1.0, 3.5, 7.0, 11.0 };
	a.sups = { 2.0, 4.5, 9.0, 12.0 };
	a.intNum = 4;

	Interval b;
	b.infs = { 4.0, 12.1, 0.0, 0.0 };
	b.sups = { 6.0, 13.1, 0.0, 0.0 };
	b.intNum = 2;

	Interval ret = a + b;
	std::println("{}", ret);
}
Interval::Interval()
	: infs(0.0), sups(0.0) {}

Interval::Interval(double inf, double sup, ThreeValuedBool def, ThreeValuedBool cont)
	: infs(inf, 0, 0, 0), sups(sup, 0, 0, 0),
	defined{ def, true, true, true }, continuous{ cont, true, true, true } {}

ThreeValuedBool Interval::CombineDefined(ThreeValuedBool dom1, ThreeValuedBool dom2) const
{
	return { dom1.inf && dom2.inf, dom1.sup && dom2.sup };
}
}