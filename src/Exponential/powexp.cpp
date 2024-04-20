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

	if (totalSplitNum <= 4)
	{
		// Perfect exp is possible
		Interval yInts = PerfectRound(roundedInfs, y.intNum, dels, std::bit_cast<uint32_t>(newDef), newAllDef, newAllCont);
		__m256d pows = PowExpSimd{ x }(yInts.infs);
		yInts.infs = pows;
		yInts.sups = pows;
		return yInts;
	}
	else
	{
		size_t writeIdx = 0;
		double newInfsMem[8], newSupsMem[8];
		std::array<Trinary, 16> newDefMem;

		// Perform imperfect exp
		for (size_t i = 0; i < y.intNum; i++)
		{
			if (newDef[i] == F) continue;
			bool hasPos = false;
			bool hasNeg = false;

			double inf = EXTRACT(roundedInfs, i);
			double sup = EXTRACT(roundedSups, i);

			// Compute lowest/highest for even/odd
			double smallestEven = inf + PosMod(inf, 2.0);
			double largestEven = sup - PosMod(sup, 2.0);
			if (smallestEven <= largestEven) hasPos = true;

			// Compute lowest/highest for even/odd
			double smallestOdd = inf - PosMod(inf, 2.0) + 1.0;
			double largestOdd = sup + PosMod(sup, 2.0) - 1.0;
			if (smallestOdd <= largestOdd) hasNeg = true;

			// Write negative results to output
			if (hasNeg)
			{
				double negPow1 = std::pow(x, smallestOdd);
				double negPow2 = std::pow(x, largestOdd);
				double newNegInf = std::min(negPow1, negPow2);
				double newNegSup = std::max(negPow1, negPow2);

				newInfsMem[writeIdx] = newNegInf;
				newSupsMem[writeIdx] = newNegSup;
				newDefMem[writeIdx] = newDef[i];
				writeIdx++;
			}

			// Write positive results to output
			if (hasPos)
			{
				double posPow1 = std::pow(x, smallestEven);
				double posPow2 = std::pow(x, largestEven);
				double newPosInf = std::min(posPow1, posPow2);
				double newPosSup = std::max(posPow1, posPow2);

				newInfsMem[writeIdx] = newPosInf;
				newSupsMem[writeIdx] = newPosSup;
				newDefMem[writeIdx] = newDef[i];
				writeIdx++;
			}
		}

		// Load memory to packs
		__m256d newInfs[2], newSups[2];
		for (size_t i = 0; i < 2; i++)
		{
			newInfs[i] = _mm256_loadu_pd(newInfsMem + i * 4);
			newSups[i] = _mm256_loadu_pd(newSupsMem + i * 4);
		}

		return Reduce(newInfs, newSups, newDefMem.data(), newAllDef, newAllCont, writeIdx);
	}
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