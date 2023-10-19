#include "ThreeValuedBool.h"

#include <cassert>

namespace hotia
{
ThreeValuedBool::ThreeValuedBool(bool b)
	: inf(b), sup(b) {}
ThreeValuedBool::ThreeValuedBool(bool inf_, bool sup_)
	: inf(inf_), sup(sup_)
{
#ifdef _DEBUG
	assert(inf <= sup);
#endif
}
ThreeValuedBool::ThreeValuedBool(ThreeValBoolInit init)
	: inf(init & 1), sup(init & 2) {}

bool ThreeValuedBool::DefinitelyFalse() const
{
	return !sup;
}
bool ThreeValuedBool::Indeterminate() const
{
	return !inf && sup;
}
bool ThreeValuedBool::DefinitelyTrue() const
{
	return inf;
}
}