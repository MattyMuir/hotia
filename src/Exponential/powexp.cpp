#include "powexp.h"

#include "../Sleef/hotiasleef.h"

#include "../Utility/macros.h"
#include "../Utility/domain.h"
#include "../Utility/nudge.h"
#include "../Utility/horizontal.h"
#include "../Interleave/interleave.h"
#include "../Reduction/reduce4.h"
#include "../Reduction/reduction.h"
#include "../Special/rounding.h"

namespace hotia
{

class PowExpSimd
{
public:
	PowExpSimd(double base_)
		: base(_mm256_set1_pd(base_)) {}

	__m256d operator()(__m256d x) const
	{
		return Sleef_powd4_u10avx2(base, x);
	}

protected:
	__m256d base;
};

double PosMod(double x, double b)
{
	double m = fmod(x, b);
	if (m < 0) m += b;
	return m;
}

Interval NegPowExp(double x, const Interval& y)
{
	if (x == -1.0) return NegOnePowExp(y);

	HANDLE_EMPTY(y);

	// Round the infs and sups
	__m256d roundedInfs = _mm256_ceil_pd(y.infs);
	__m256d roundedSups = _mm256_floor_pd(y.sups);

	// Calculate dels
	__m256d one = _mm256_set1_pd(1.0);
	__m256d dels = _mm256_sub_pd(roundedSups, roundedInfs);
	dels = _mm256_add_pd(dels, one);
	double totalSplitNum = HSum(dels, y.intNum);

	if (totalSplitNum == 0.0) return Interval::Empty();

	// Property handling
	__m256d defSups = _mm256_cmp_pd(dels, one, GREATER_EQUAL);
	__m256d infInt = _mm256_cmp_pd(roundedInfs, y.infs, EQUAL);
	__m256d isPoint = _mm256_cmp_pd(y.infs, y.sups, EQUAL);
	__m256d defInfs = _mm256_and_pd(infInt, isPoint);

	auto newDef = PackToTrinaries(defInfs, defSups);
	newDef = Trinary::AndArray(newDef, y.def);
	bool newAllDef = y.allDef && SIZED_ALL(defInfs, y.intNum);
	bool newAllCont = y.allCont && (totalSplitNum <= 1);

	// Perform perfect exp if possible
	if (totalSplitNum <= 4)
	{
		// Perfect exp is possible
		Interval yInts = PerfectRound(roundedInfs, y.intNum, dels, std::bit_cast<uint32_t>(newDef), newAllDef, newAllCont);
		__m256d pows = PowExpSimd{ x }(yInts.infs);
		yInts.infs = Prev(pows);
		yInts.sups = Next(pows);
		return yInts;
	}

	// Perform imperfect exp
	__m256d infsDown = roundedInfs;
	__m256d supsDown = _mm256_sub_pd(roundedSups, one);

	// Calculate pows
	__m256d infPows0, supPows0;
	UnaryInterleave(PowExpSimd{ x }, &infPows0, &supPows0, infsDown, supsDown, y.intNum);

	__m256d xPack = _mm256_set1_pd(x);
	__m256d infPows1 = _mm256_mul_pd(infPows0, xPack);
	__m256d supPows1 = _mm256_mul_pd(supPows0, xPack);

	__m256d negPows0 = _mm256_min_pd(infPows0, infPows1);
	__m256d negPows1 = _mm256_min_pd(supPows0, supPows1);
	__m256d negInfs = _mm256_min_pd(negPows0, negPows1);
	__m256d negSups = _mm256_max_pd(negPows0, negPows1);

	__m256d posPows0 = _mm256_max_pd(infPows0, infPows1);
	__m256d posPows1 = _mm256_max_pd(supPows0, supPows1);
	__m256d posInfs = _mm256_min_pd(posPows0, posPows1);
	__m256d posSups = _mm256_max_pd(posPows0, posPows1);

	// Find intervals with both pos and neg
	__m256d hasBoth = _mm256_cmp_pd(roundedInfs, roundedSups, LESS);
	uint32_t hasBothMask = _mm256_movemask_pd(hasBoth);

	// Find intervals with only positive
	__m256d zero = _mm256_setzero_pd();
	__m256d infDownPos = _mm256_cmp_pd(infPows0, zero, GREATER);
	__m256d onlyOne = _mm256_cmp_pd(roundedInfs, roundedSups, GREATER_EQUAL);
	__m256d onlyPos = _mm256_and_pd(onlyOne, infDownPos);

	// Blend in positive results for intervals with only positive
	__m256d newInfs[2], newSups[2];
	newInfs[0] = _mm256_blendv_pd(negInfs, posInfs, onlyPos);
	newSups[0] = _mm256_blendv_pd(negSups, posSups, onlyPos);

	// Append positive results for intervals with both
	std::array<Trinary, 16> newDefExt;
	memcpy(newDefExt.data(), newDef.data(), 4);
	size_t writeIdx = y.intNum;
	for (size_t i = 0; i < y.intNum; i++)
	{
		if (hasBothMask & (1 << i))
		{
			EXTRACT(newInfs[writeIdx / 4], writeIdx % 4) = EXTRACT(posInfs, i);
			EXTRACT(newSups[writeIdx / 4], writeIdx % 4) = EXTRACT(posSups, i);
			newDefExt[writeIdx] = newDef[i];
			writeIdx++;
		}
	}

	// Nudging
	for (size_t i = 0; i < (writeIdx + 3) / 4; i++)
	{
		newInfs[i] = BigPrev(newInfs[i]);
		newSups[i] = BigNext(newSups[i]);
	}

	return Reduce(newInfs, newSups, newDefExt.data(), newAllDef, newAllCont, writeIdx);
}

static inline __m256d IsEven(__m256d x)
{
	__m256d halved = _mm256_mul_pd(x, _mm256_set1_pd(0.5));
	__m256d trunc = _mm256_round_pd(halved, _MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC);
	__m256d doubled = _mm256_add_pd(trunc, trunc);
	return _mm256_cmp_pd(x, doubled, EQUAL);
}

static inline uint32_t ToByteMask(__m256d mask, size_t num)
{
	uint32_t bitMask = _mm256_movemask_pd(mask);
	uint32_t maskExt = _pdep_u32(bitMask, 0x01'01'01'01);
	maskExt *= 0xff;
	maskExt &= (1ULL << (num * 8)) - 1;
	return maskExt;
}

Interval NegOnePowExp(const Interval& y)
{
	HANDLE_EMPTY(y);

	// Compute rounded endpoints
	__m256d infRound = _mm256_ceil_pd(y.infs);
	__m256d supRound = _mm256_floor_pd(y.sups);

	// Compute useful masks
	__m256d hasInt = _mm256_cmp_pd(supRound, infRound, GREATER_EQUAL);
	__m256d hasBoth = _mm256_cmp_pd(supRound, infRound, GREATER);
	__m256d infIsEven = IsEven(infRound);

	// Update properties
	__m256d defInfs = _mm256_and_pd(_mm256_cmp_pd(y.infs, y.sups, EQUAL), _mm256_cmp_pd(y.infs, infRound, EQUAL));
	auto newDef = PackToTrinaries(defInfs, hasInt);
	newDef = Trinary::AndArray(newDef, y.def);
	bool newAllDef = y.allDef && SIZED_ALL(defInfs, y.intNum);

	// Determine if interval contains even / odd integers
	__m256d hasOdd = _mm256_and_pd(_mm256_or_pd(hasBoth, NOT(infIsEven)), hasInt);
	__m256d hasEven = _mm256_and_pd(_mm256_or_pd(hasBoth, infIsEven), hasInt);

	// Horizontally combine def properties
	Trinary negDef = HAndOr(newDef, ToByteMask(hasOdd, y.intNum));
	Trinary posDef = HAndOr(newDef, ToByteMask(hasEven, y.intNum));

	bool hasNeg = SIZED_ANY(hasOdd, y.intNum) && (negDef != F);
	bool hasPos = SIZED_ANY(hasEven, y.intNum) && (posDef != F);

	size_t newNum = hasNeg + hasPos;
	bool newAllCont = y.allCont && (newNum <= 1);

	// Pack into return
	size_t writeIdx = 0;
	double newInfs[4], newSups[4];
	std::array<Trinary, 4> finalDef;
	if (hasNeg)
	{
		newInfs[writeIdx] = -1;
		newSups[writeIdx] = -1;
		finalDef[writeIdx] = negDef;
		writeIdx++;
	}
	if (hasPos)
	{
		newInfs[writeIdx] = 1;
		newSups[writeIdx] = 1;
		finalDef[writeIdx] = posDef;
	}

	return Interval{ _mm256_loadu_pd(newInfs), _mm256_loadu_pd(newSups), newNum, finalDef, newAllDef, newAllCont };
}

Interval ZeroPowExp(const Interval& y)
{
	HANDLE_EMPTY(y);

	// Property tracking
	auto [defInfs, defSups] = IntervalAbove(y.infs, y.sups, 0.0);

	Trinary domain{ SIZED_ALL(defInfs, y.intNum), SIZED_ANY(defSups, y.intNum) };
	if (!domain.Sup()) return Interval::Empty();
	Trinary newDef = y.Def() && domain;
	bool newAllDef = y.allDef && newDef.Inf();

	// Return
	__m256d zero = _mm256_setzero_pd();
	return Interval{ zero, zero, 1, { newDef, F, F, F }, newAllDef, y.allCont };
}

Interval PosPowExp(double x, const Interval& y)
{
	HANDLE_EMPTY(y);

	// Compute exponentials
	__m256d newInfs, newSups;
	UnaryInterleave(PowExpSimd{ x }, &newInfs, &newSups, y.infs, y.sups, y.intNum);

	// Nudging
	newInfs = Prev(newInfs);
	newSups = Next(newSups);

	return Reduce4(newInfs, newSups, y.def.data(), y.allDef, y.allCont, y.intNum);
}

Interval pow(double x, const Interval& y)
{
	if (x < 0.0) return NegPowExp(x, y);
	if (x == 0.0) return ZeroPowExp(y);
	return PosPowExp(x, y);
}

} // End namespace hotia