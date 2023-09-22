#pragma once
#include <cstdint>

namespace hotia
{
	struct ThreeValuedBool
	{
		ThreeValuedBool(bool b);
		ThreeValuedBool(bool inf_, bool sup_);

		bool DefinitelyFalse() const;
		bool Indeterminate() const;
		bool DefinitelyTrue() const;

		bool inf, sup;
	};
}