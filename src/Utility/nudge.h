#pragma once
#include <bit>
#include <limits>

#include <immintrin.h>

#include "macros.h"

namespace hotia
{

// Helpers
__m256d Abs(__m256d x);
__m256d IsFinite(__m256d x);
__m256d IsNotFinite(__m256d x);
__m256d IsInfinity(__m256d x);
__m256d IsNegInfinity(__m256d x);
__m256d IsNaN(__m256d x);
__m256d IsDenorm(__m256d x);
__m256d IsDenormOrZero(__m256d x);

// Nudging
__m256d Next(__m256d x);
__m256d Prev(__m256d x);
__m256d MulNext(double NudgeFactor, __m256d x);
__m256d MulPrev(double NudgeFactor, __m256d x);
__m256d BigNext(__m256d x);
__m256d BigPrev(__m256d x);

// Versions of next and prev which preserve zero
__m256d NextPZ(__m256d x);
__m256d PrevPZ(__m256d x);
__m256d MulNextPZ(double NudgeFactor, __m256d x);
__m256d MulPrevPZ(double NudgeFactor, __m256d x);
__m256d MulNextPZ(__m256d NudgeFactor, __m256d x);
__m256d MulPrevPZ(__m256d NudgeFactor, __m256d x);

} // End namespace hotia