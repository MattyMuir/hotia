#pragma once
#include <ValuePack.h>

#include "ThreeValuedBool.h"

namespace hotia
{
	class Interval
	{
	public:
		// Constructors
		Interval(double x);
		Interval(double inf, double sup);

		Interval operator+(Interval i);

	protected:
		ValuePack<double, 4> infs, sups;
		uint32_t intNum = 1;
		ThreeValuedBool defined[4]{ { true, true }, { true, true }, { true, true }, { true, true } };
		ThreeValuedBool continuous[4]{ { true, true }, { true, true }, { true, true }, { true, true } };

		// Internal constructors
		// Single interval constructor
		Interval(double inf, double sup, ThreeValuedBool def, ThreeValuedBool cont);

		ThreeValuedBool CombineDefined(ThreeValuedBool dom1, ThreeValuedBool dom2);
	};
}