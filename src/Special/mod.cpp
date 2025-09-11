#include "mod.h"

#include "../Utility/macros.h"
#include "../Utility/extract.h"
#include "../Utility/nudge.h"
#include "../Utility/compress.h"
#include "../Utility/horizontal.h"
#include "../Sleef/hotiasleef.h"
#include "../Interleave/interleave.h"
#include "../Reduction/prereduction.h"
#include "../Reduction/reduction.h"

namespace hotia
{

struct ModFixedYSimd
{
	ModFixedYSimd(double y)
		: yPack(_mm256_set1_pd(y)) {}

	__m256d operator()(__m256d x) const
	{
		__m256d zero = _mm256_setzero_pd();
		__m256d xGt = _mm256_cmp_pd(x, zero, GREATER);
		__m256d xLt = _mm256_cmp_pd(x, zero, LESS);
		__m256d yGt = _mm256_cmp_pd(yPack, zero, GREATER);
		__m256d yLt = _mm256_cmp_pd(yPack, zero, LESS);
		__m256d needsCorrection = _mm256_or_pd(_mm256_and_pd(xGt, yLt), _mm256_and_pd(xLt, yGt));
		__m256d ret = Sleef_fmodd4_avx2(x, yPack);
		ret = _mm256_add_pd(ret, _mm256_and_pd(yPack, needsCorrection));
		return ret;
	}

	__m256d yPack;
};

static inline double FloorMod(double x, double y)
{
	double ret = fmod(x, y);
	if (x * y < 0) ret += y;
	return ret;
}

static inline double NumSegments(double xInf, double yInf, double xSup, double ySup)
{
	if (yInf == 0) yInf = 0;
	if (ySup == 0) ySup = 0;
	double min = (xInf < 0) ? xInf / yInf : xInf / ySup;
	double max = (xInf < 0) ? xSup / ySup : xSup / yInf;

	return floor(max) - floor(min) + 1;
}

static inline size_t ModSingleYPos(double* newInfs, double* newSups, double xInf, double yInf, double xSup, double ySup)
{
	if (ySup == 0) return 0;
	bool splits = true;
	double inf = NAN, splitSup = NAN, splitInf = NAN, sup = NAN;

	double numSeg = NumSegments(xInf, yInf, xSup, ySup);
	if (numSeg == 1)
	{
		splits = false;
		if (xInf > 0)
		{
			inf = FloorMod(xInf, ySup);
			sup = FloorMod(xSup, yInf);
			goto ret;
		}
		else
		{
			inf = FloorMod(xInf, yInf);
			sup = FloorMod(xSup, ySup);
			goto ret;
		}
	}

	// Since there is more than 1 segment, the inf is always 0
	inf = 0;

	if (xInf == 0)
	{
		splits = false;
		sup = std::min(ySup, xSup);
		goto ret;
	}
	if (xInf < 0)
	{
		if (numSeg > 2)
		{
			splits = false;
			if (xSup >= 0)
				sup = ySup;
			else
			{
				sup = std::max(xInf / floor(xSup / ySup), FloorMod(xSup, ySup));
				sup = std::min(sup, ySup);
			}
			goto ret;
		}
		if (xSup < 0)
		{
			splitInf = FloorMod(xInf, yInf);
			splitSup = FloorMod(xSup, ySup);
			splits = splitInf > splitSup;
			sup = std::max(xInf / (floor(xSup / ySup)), splitSup);
			sup = std::min(sup, ySup);
			goto ret;
		}

		splitInf = FloorMod(xInf, yInf);
		splitSup = xSup;
		splits = splitInf > splitSup;
		sup = ySup;
		goto ret;
	}
	if (xInf > 0)
	{
		if (numSeg > 2)
		{
			splitInf = FloorMod(xInf, ySup);
			splitSup = xSup / (floor(xInf / ySup) + 2);
			splits = splitInf > splitSup;
			sup = std::min(xSup / (floor(xInf / ySup) + 1), ySup);
			goto ret;
		}

		splitInf = FloorMod(xInf, ySup);
		splitSup = FloorMod(xSup, yInf);
		splits = splitInf > splitSup;
		sup = std::min(xSup / (floor(xInf / ySup) + 1), ySup);
		goto ret;
	}

ret:
	if (splits)
	{
		newInfs[0] = inf;
		newSups[0] = splitSup;
		newInfs[1] = splitInf;
		newSups[1] = sup;
		return 2;
	}

	newInfs[0] = inf;
	newSups[0] = sup;
	return 1;
}

static inline size_t ModSingle(double* newInfs, double* newSups, double xInf, double yInf, double xSup, double ySup)
{
	if (yInf >= 0) return ModSingleYPos(newInfs, newSups, xInf, yInf, xSup, ySup);
	if (ySup > 0)
	{
		double negInfs[2], negSups[2], posInfs[2], posSups[2];
		size_t negNum = ModSingle(negInfs, negSups, xInf, yInf, xSup, 0);
		size_t posNum = ModSingle(posInfs, posSups, xInf, 0, xSup, ySup);

		if (negNum + posNum == 2)
		{
			if (negSups[0] == 0 && posInfs[0] == 0)
			{
				newInfs[0] = negInfs[0];
				newSups[0] = posSups[0];
				return 1;
			}

			newInfs[0] = negInfs[0];
			newSups[0] = negSups[0];
			newInfs[1] = negInfs[1];
			newSups[1] = negSups[1];
			return 2;
		}

		if (posNum == 2)
		{
			newInfs[0] = negInfs[0];
			newSups[0] = posSups[0];
			newInfs[1] = posInfs[1];
			newSups[1] = posSups[1];
			return 2;
		}

		newInfs[0] = negInfs[0];
		newSups[0] = negSups[0];
		newInfs[1] = negInfs[1];
		newSups[1] = posSups[0];
		return 2;
	}

	double infs[2], sups[2];
	size_t num = ModSingleYPos(infs, sups, -xSup, -ySup, -xInf, -yInf);
	for (size_t i = 0; i < num; i++)
	{
		newInfs[i] = -sups[num - i - 1];
		newSups[i] = -infs[num - i - 1];
	}

	return num;
}

Interval mod(const Interval& x, const Interval& y)
{
	HANDLE_EMPTY2(x, y);
	DISPATCH_SCALAR2(mod, x, y)

	Interval reducedX{ x };
	Interval reducedY{ y };
	PreReduction(reducedX, reducedY);

	size_t writeIdx = 0;
	double newInfsMem[16], newSupsMem[16];
	std::array<Trinary, 16> newDef;
	bool newAllDef = x.allDef && y.allDef;
	bool newAllCont = x.allCont && y.allCont;

	for (size_t yIdx = 0; yIdx < reducedY.intNum; yIdx++)
	{
		for (size_t xIdx = 0; xIdx < reducedX.intNum; xIdx++)
		{
			double xInf = EXTRACT(reducedX.infs, xIdx);
			double xSup = EXTRACT(reducedX.sups, xIdx);
			double yInf = EXTRACT(reducedY.infs, yIdx);
			double ySup = EXTRACT(reducedY.sups, yIdx);

			// Calculate range
			size_t splitNum = ModSingle(newInfsMem + writeIdx, newSupsMem + writeIdx, xInf, yInf, xSup, ySup);

			// Property tracking
			newAllCont &= (splitNum < 2);
			Trinary def = reducedX.def[xIdx] && reducedY.def[yIdx];
			def &= Trinary{ (yInf > 0) || (ySup < 0), (yInf != 0) || (ySup != 0) };
			newAllDef &= def.Inf();
			for (size_t i = 0; i < splitNum; i++) newDef[writeIdx + i] = def;
			writeIdx += splitNum;
		}
	}

	// Load to packs and nudge
	__m256d newInfs[4], newSups[4];
	for (size_t i = 0; i < (writeIdx + 3) / 4; i++)
	{
		newInfs[i] = PrevN<1>(_mm256_loadu_pd(newInfsMem + i * 4));
		newSups[i] = NextN<1>(_mm256_loadu_pd(newSupsMem + i * 4));
	}

	return Reduce(newInfs, newSups, newDef, newAllDef, newAllCont, writeIdx);
}

static inline bool IsPowerOf2(double x)
{
	uint64_t bits = std::bit_cast<uint64_t>(x);

	uint64_t exponent = (bits >> 52) & 0x7ff;
	uint64_t mantissa = bits & 0xfffffffffffff;

	if (exponent == 0) return (mantissa & (mantissa - 1)) == 0;
	return mantissa == 0;
}

Interval mod(const Interval& x, double y)
{
	HANDLE_EMPTY(x);
	if (y == 0) return Interval::Empty();

	// Calculate mods and nudge
	__m256d infMods, supMods;
	UnaryInterleave(ModFixedYSimd{ y }, &infMods, &supMods, x.infs, x.sups, x.intNum);
	if (!IsPowerOf2(y))
	{
		infMods = Prev(infMods);
		supMods = Next(supMods);
	}

	// Determine splitting and spanning intervals
	__m256d splitting = _mm256_cmp_pd(supMods, infMods, LESS);
	splitting = _mm256_and_pd(splitting, ContainerMask(x.intNum));
	__m256d spanning = _mm256_cmp_pd(_mm256_sub_pd(x.sups, x.infs), _mm256_set1_pd(::abs(y)), GREATER_EQUAL);

	// Early exit if any intervals are spanning
	if (SIZED_ANY(spanning, x.intNum))
		return Interval{ std::min(0.0, y), std::max(0.0, y), x.Def(), false};

	// Count number of splitting intervals
	uint32_t noSplitMask = ~_mm256_movemask_pd(splitting) & ((1 << x.intNum) - 1);
	uint32_t noSplitNum = std::popcount(noSplitMask);

	// Calculate bounds of non splitting intervals
	__m256d newInfs, newSups;
	std::array<Trinary, 4> newDef;
	CompressInterval(&newInfs, &newSups, &newDef, infMods, supMods, x.def, noSplitMask);
	if (noSplitNum == 3 && ANY(splitting))
	{
		ThreeReduce(newInfs, newSups, newDef);
		noSplitNum = 2;
	}

	// Calculate bounds of splitting intervals
	double splitInf = HMin(_mm256_blendv_pd(_mm256_set1_pd(INFINITY), infMods, splitting));
	double splitSup = HMax(_mm256_blendv_pd(_mm256_set1_pd(-INFINITY), supMods, splitting));
	Trinary splitDef = HAndOr(x.def, splitting);

	// Insert splitting intervals into results
	size_t newNum = noSplitNum;
	if (ANY(splitting))
	{
		EXTRACT(newInfs, newNum) = std::min(0.0, y);
		EXTRACT(newSups, newNum) = splitSup;
		EXTRACT(newInfs, newNum + 1) = splitInf;
		EXTRACT(newSups, newNum + 1) = std::max(0.0, y);

		newDef[newNum] = splitDef;
		newDef[newNum + 1] = splitDef;

		newNum += 2;
	}

	bool newAllCont = x.allCont && NONE(splitting);
	return Interval{ newInfs, newSups, newNum, newDef, x.allDef, newAllCont };
}

Interval mod(double x, const Interval& y)
{
	return Interval::Empty();
	//return mod(Interval{ x }, y);
}

} // End namespace hotia
