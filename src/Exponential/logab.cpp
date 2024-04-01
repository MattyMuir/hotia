#include "logab.h"

#include <limits>

#include "../Utility/macros.h"
#include "../Utility/domain.h"
#include "../Reduction/reduction.h"

namespace hotia
{

struct PackPair
{
	__m256d inf, sup;
};

std::pair<double, double> GetRange(double bInf, double bSup, double xInf, double xSup,
	double bInfLog, double bSupLog, double xInfLog, double xSupLog)
{
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	bool useBi;

	// Calculate inf
	double infNumer = (bSup <= 1.0) ? xSupLog : xInfLog;
	useBi = (xSup <= 1.0) || ((bInf > 1.0) && (xInf < 1.0));
	double infDenom = (useBi) ? bInfLog : bSupLog;
	double newInf = infNumer / infDenom;

	// Calculate sup
	double supNumer = (bInf >= 1.0) ? xSupLog : xInfLog;
	useBi = (xInf >= 1.0) || ((bInf > 1.0) && (xSup > 1.0));
	double supDenom = (useBi) ? bInfLog : bSupLog;
	double newSup = supNumer / supDenom;

	// Add -Infinity
	if (bInf < 1.0 && bSup > 1.0) newInf = -Infinity;
	if (bSup == 1.0 && xSup > 1.0) newInf = -Infinity;
	if (bInf == 1.0 && xInf < 1.0) newInf = -Infinity;

	// Add +Infinity
	if (bInf < 1.0 && bSup > 1.0) newSup = Infinity;
	if (bSup == 1.0 && xInf < 1.0) newSup = Infinity;
	if (bInf == 1.0 && xSup > 1.0) newSup = Infinity;

	// Turn -0.0 into 0.0
	if (newInf == 0.0) newInf = 0.0;
	if (newSup == 0.0) newSup = 0.0;

	return { newInf, newSup };
}

PackPair GetRange(__m256d bInf, __m256d bSup, __m256d xInf, __m256d xSup,
	__m256d bInfLog, __m256d bSupLog, __m256d xInfLog, __m256d xSupLog)
{
	// Constants
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d one = _mm256_set1_pd(1.0);

	// Comparisons
	__m256d bInfLT = _mm256_cmp_pd(bInf, one, LESS);
	__m256d bInfEQ = _mm256_cmp_pd(bInf, one, EQUAL);
	__m256d bInfGT = _mm256_cmp_pd(bInf, one, GREATER);

	__m256d bSupLE = _mm256_cmp_pd(bSup, one, LESS_EQUAL);
	__m256d bSupEQ = _mm256_cmp_pd(bSup, one, EQUAL);
	__m256d bSupGT = _mm256_cmp_pd(bSup, one, GREATER);

	__m256d xInfLT = _mm256_cmp_pd(xInf, one, LESS);
	__m256d xInfGE = _mm256_cmp_pd(xInf, one, GREATER_EQUAL);

	__m256d xSupLE = _mm256_cmp_pd(xSup, one, LESS_EQUAL);
	__m256d xSupGT = _mm256_cmp_pd(xSup, one, GREATER);

	// Calculate new infs
	__m256d infNumer = _mm256_blendv_pd(xInfLog, xSupLog, bSupLE);
	__m256d useBi1 = _mm256_or_pd(_mm256_and_pd(bInfGT, xInfLT), xSupLE);
	__m256d infDenom = _mm256_blendv_pd(bSupLog, bInfLog, useBi1);
	__m256d newInfs = _mm256_div_pd(infNumer, infDenom);

	// Calculate new sups
	__m256d supNumer = _mm256_blendv_pd(xSupLog, xInfLog, bSupLE);
	__m256d useBi2 = _mm256_or_pd(_mm256_and_pd(bInfGT, xSupGT), xInfGE);
	__m256d supDenom = _mm256_blendv_pd(bSupLog, bInfLog, useBi2);
	__m256d newSups = _mm256_div_pd(supNumer, supDenom);

	// Add -Infinity
	__m256d addNegInfty = _mm256_and_pd(bInfLT, bSupGT); // Remove
	addNegInfty = _mm256_or_pd(addNegInfty, _mm256_and_pd(bSupEQ, xSupGT));
	addNegInfty = _mm256_or_pd(addNegInfty, _mm256_and_pd(bInfEQ, xInfLT));
	newInfs = _mm256_blendv_pd(newInfs, _mm256_set1_pd(-Infinity), addNegInfty);

	// Add +Infinity
	__m256d addPosInfty = _mm256_and_pd(bInfLT, bSupGT); // Remove
	addPosInfty = _mm256_or_pd(addPosInfty, _mm256_and_pd(bSupEQ, xInfLT));
	addPosInfty = _mm256_or_pd(addPosInfty, _mm256_and_pd(bInfEQ, xSupGT));
	newSups = _mm256_blendv_pd(newSups, _mm256_set1_pd(Infinity), addPosInfty);

	// Turn -0.0 into 0.0
	__m256d zero = _mm256_setzero_pd();
	__m256d infZero = _mm256_cmp_pd(newInfs, zero, EQUAL);
	newInfs = _mm256_blendv_pd(newInfs, zero, infZero);

	__m256d supZero = _mm256_cmp_pd(newSups, zero, EQUAL);
	newSups = _mm256_blendv_pd(newSups, zero, supZero);

	return { newInfs, newSups };
}

Interval log(const Interval& b, const Interval& x)
{
	// Determine resulting domains of b and x
	__m256d zero = _mm256_setzero_pd();
	__m256d bDefInfs = _mm256_cmp_pd(b.infs, zero, GREATER);
	__m256d bDefSups = _mm256_cmp_pd(b.sups, zero, GREATER);
	__m256d xDefInfs = _mm256_cmp_pd(x.infs, zero, GREATER);
	__m256d xDefSups = _mm256_cmp_pd(x.sups, zero, GREATER);

	// Make TF if b contains one
	__m256d one = _mm256_set1_pd(1.0);
	__m256d infBelowOne = _mm256_cmp_pd(b.infs, one, LESS_EQUAL);
	__m256d supAboveOne = _mm256_cmp_pd(b.sups, one, GREATER_EQUAL);
	__m256d containsOne = _mm256_or_pd(infBelowOne, supAboveOne);
	bDefInfs = _mm256_andnot_pd(containsOne, bDefInfs);

	// Make F if b = 1
	__m256d infIsOne = _mm256_cmp_pd(b.infs, one, EQUAL);
	__m256d supIsOne = _mm256_cmp_pd(b.sups, one, EQUAL);
	__m256d bIsOne = _mm256_and_pd(infIsOne, supIsOne);
	bDefSups = _mm256_andnot_pd(bIsOne, bDefSups);

	// Convert to trinaries
	auto bDef = PackToTrinaries(bDefInfs, bDefSups);
	auto xDef = PackToTrinaries(xDefInfs, xDefSups);

	// AND with original def
	bDef = Trinary::AndArray(bDef, b.def);
	xDef = Trinary::AndArray(xDef, x.def);

	bool newAllDef = x.allDef;
	bool newAllCont = x.allCont;

	// Clamp infs above zero
	__m256d clampedbInfs = _mm256_max_pd(b.infs, zero);
	__m256d clampedxInfs = _mm256_max_pd(x.infs, zero);

	STOREN(clampedbInfs, bInfs);
	STOREN(b.sups, bSups);
	STOREN(clampedxInfs, xInfs);
	STOREN(x.sups, xSups);

	static constexpr double Infinity = std::numeric_limits<double>::infinity();

	// Compute values
	size_t writeIdx = 0;
	double newInfs[16], newSups[16];
	std::array<Trinary, 16> newDef;
	bool hadSplits = false;
	double splitNegSup = -Infinity, splitPosInf = Infinity;
	Trinary splitDef = TF;
	for (size_t bIdx = 0; bIdx < b.intNum; bIdx++)
	{
		for (size_t xIdx = 0; xIdx < x.intNum; xIdx++)
		{
			Trinary def = bDef[bIdx] && xDef[xIdx];
			newAllDef &= def.Inf();
			if (def == F) continue;

			// Compute logs
			double logbInf = std::log(bInfsMem[bIdx]);
			double logbSup = std::log(bSupsMem[bIdx]);
			double logxInf = std::log(xInfsMem[xIdx]);
			double logxSup = std::log(xSupsMem[xIdx]);

			if (bInfsMem[bIdx] < 1.0 && bSupsMem[bIdx] > 1.0) // Splitting
			{
				newAllCont = false;

				if (xInfsMem[bIdx] <= 1.0 && xSupsMem[bIdx] >= 1.0)
				{
					// [-Inf, Inf] interval
					newInfs[writeIdx] = -Infinity;
					newSups[writeIdx] = Infinity;
					newDef[writeIdx] = def;
					writeIdx++;
				}
				else
				{
					hadSplits = true;
					splitDef = Trinary::AndOr(splitDef, def);

					double maxNeg = (xSupsMem[xIdx] < 1.0) ? (logxSup / logbSup) : (logxInf / logbInf);
					splitNegSup = std::max(splitNegSup, maxNeg);

					double minPos = (xSupsMem[xIdx] < 1.0) ? (logxSup / logbInf) : (logxInf / logbSup);
					splitPosInf = std::min(splitPosInf, minPos);
				}
			}
			else // Not splitting
			{
				double newInf = (bSupsMem[bIdx] <= 1.0) ? logxSup : logxInf;
				bool useLogbInf = (xSupsMem[xIdx] <= 1.0) || (bInfsMem[bIdx] > 1.0) && !(xInfsMem[xIdx] > 1.0);
				newInf /= (useLogbInf) ? logbInf : logbSup;

				double newSup = (bSupsMem[bIdx] > 1.0) ? logxSup : logxInf;
				useLogbInf = (xInfsMem[xIdx] >= 1.0) || (bInfsMem[bIdx] > 1.0) && !(xSupsMem[xIdx] < 1.0);
				newSup /= (useLogbInf) ? logbInf : logbSup;

				// newInf = -Infinity
				if (bSupsMem[bIdx] == 1.0 && xSupsMem[xIdx] > 1.0) newInf = -Infinity;
				if (bInfsMem[bIdx] == 1.0 && xInfsMem[xIdx] < 1.0) newInf = -Infinity;

				// newSup = Infinity
				if (bSupsMem[bIdx] == 1.0 && xInfsMem[xIdx] < 1.0) newSup = Infinity;
				if (bInfsMem[bIdx] == 1.0 && xSupsMem[xIdx] > 1.0) newSup = Infinity;

				// Write to array
				newInfs[writeIdx] = newInf;
				newSups[writeIdx] = newSup;
				newDef[writeIdx] = def;
				writeIdx++;
			}
		}
	}

	// Insert splitting intervals
	if (hadSplits)
	{
		newInfs[writeIdx] = -Infinity;
		newSups[writeIdx] = splitNegSup;
		newDef[writeIdx] = splitDef;
		writeIdx++;

		newInfs[writeIdx] = splitPosInf;
		newSups[writeIdx] = Infinity;
		newDef[writeIdx] = splitDef;
		writeIdx++;
	}

	if (writeIdx == 0) return Interval::Empty();

	// Load to packs
	__m256d newInfsPacks[4], newSupsPacks[4];
	for (size_t i = 0; i < 4; i++)
	{
		newInfsPacks[i] = _mm256_loadu_pd(newInfs + i * 4);
		newSupsPacks[i] = _mm256_loadu_pd(newSups + i * 4);
	}

	return Reduce(newInfsPacks, newSupsPacks, newDef.data(), newAllDef, newAllCont, writeIdx);
}

} // End namespace hotia