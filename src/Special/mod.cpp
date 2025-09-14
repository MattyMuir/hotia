// NOLINTBEGIN(readability-function-cognitive-complexity)

#include "mod.h"

#include "../Utility/macros.h"
#include "../Utility/extract.h"
#include "../Utility/nudge.h"
#include "../Utility/compress.h"
#include "../Utility/horizontal.h"
#include "../Utility/domain.h"
#include "../Sleef/hotiasleef.h"
#include "../Interleave/interleave.h"
#include "../Reduction/prereduction.h"
#include "../Reduction/reduction.h"

namespace hotia
{

static inline __m256d FloorMod(__m256d x, __m256d y);

struct ModFixedYSimd
{
	ModFixedYSimd(double y)
		: yPack(_mm256_set1_pd(y)) {}

	__m256d operator()(__m256d x) const
	{
		return FloorMod(x, yPack);
	}

	__m256d yPack;
};

struct ModFixedXSimd
{
	ModFixedXSimd(double x)
		: xPack(_mm256_set1_pd(x)) {}

	__m256d operator()(__m256d y) const
	{
		return FloorMod(xPack, y);
	}

	__m256d xPack;
};

static inline double FloorMod(double x, double y)
{
	double ret = std::fmod(x, y);
	if (x * y < 0) ret += y;
	return ret;
}

static inline __m256d FloorMod(__m256d x, __m256d y)
{
	const __m256d IntLimit = _mm256_set1_pd((double)(1ULL << 53));
	__m256d useFast = _mm256_cmp_pd(Abs(x), _mm256_mul_pd(Abs(y), IntLimit), LESS);
	if (ALL(useFast))
	{
		__m256d quot = _mm256_floor_pd(_mm256_div_pd(x, y));
		__m256d negY = _mm256_sub_pd(_mm256_setzero_pd(), y);
		return _mm256_fmadd_pd(quot, negY, x);
	}

	__m256d zero = _mm256_setzero_pd();
	__m256d xGt = _mm256_cmp_pd(x, zero, GREATER);
	__m256d xLt = _mm256_cmp_pd(x, zero, LESS);
	__m256d yGt = _mm256_cmp_pd(y, zero, GREATER);
	__m256d yLt = _mm256_cmp_pd(y, zero, LESS);
	__m256d needsCorrection = _mm256_or_pd(_mm256_and_pd(xGt, yLt), _mm256_and_pd(xLt, yGt));
	__m256d ret = Sleef_fmodd4_avx2(x, y);
	ret = _mm256_add_pd(ret, _mm256_and_pd(y, needsCorrection));
	return ret;
}

/// Calculates floor(x / y) accurately
static inline double DivFloor(double x, double y)
{
	double quot = x / y;
	double floored = std::floor(quot);
	if (floored == quot)
	{
		double err = std::fma(quot, y, -x);
		if (err != 0 && y > 0 == err > 0) return floored - 1;
	}
	return floored;
}

/// Calculates floor(x / y) accurately
static inline __m256d DivFloor(__m256d x, __m256d y)
{
	__m256d quotient = _mm256_div_pd(x, y);
	__m256d err = _mm256_fmsub_pd(quotient, y, x);
	__m256d floored = _mm256_floor_pd(quotient);
	__m256d isInt = _mm256_cmp_pd(floored, quotient, _CMP_EQ_OQ);
	__m256d roundedUp = _mm256_andnot_pd(_mm256_xor_pd(err, y), _mm256_cmp_pd(err, _mm256_setzero_pd(), _CMP_NEQ_OQ));
	__m256d one = _mm256_set1_pd(1.0);
	floored = _mm256_blendv_pd(floored, _mm256_sub_pd(floored, one), _mm256_and_pd(isInt, roundedUp));
	return floored;
}

/// Returns the number of segments, and if the range was continuous
static inline std::pair<size_t, bool> ModSingleYPos(double* newInfs, double* newSups, double xInf, double yInf, double xSup, double ySup)
{
	if (ySup == 0) return { 0, false };
	bool splits = true;
	bool continuous = false;
	double inf = NAN, splitSup = NAN, splitInf = NAN, sup = NAN;

	double iiSeg = DivFloor(xInf, yInf);
	double isSeg = DivFloor(xInf, ySup);
	double siSeg = DivFloor(xSup, yInf);
	double ssSeg = DivFloor(xSup, ySup);
	double numSeg = std::max(std::max(iiSeg, isSeg), std::max(siSeg, ssSeg)) - std::min(std::min(iiSeg, isSeg), std::min(siSeg, ssSeg));
	if (numSeg == 1)
	{
		splits = false;
		continuous = true;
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
				sup = std::max(xInf / ssSeg, FloorMod(xSup, ySup));
				sup = std::min(sup, ySup);
			}
			goto ret;
		}
		if (xSup < 0)
		{
			splitInf = FloorMod(xInf, yInf);
			splitSup = FloorMod(xSup, ySup);
			splits = splitInf > splitSup;
			sup = std::max(xInf / (ssSeg), splitSup);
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
			splitSup = xSup / (isSeg + 2);
			splits = splitInf > splitSup;
			sup = std::min(xSup / (isSeg + 1), ySup);
			goto ret;
		}

		splitInf = FloorMod(xInf, ySup);
		splitSup = FloorMod(xSup, yInf);
		splits = splitInf > splitSup;
		sup = std::min(xSup / (isSeg + 1), ySup);
		goto ret;
	}

ret:
	if (splits)
	{
		newInfs[0] = inf;
		newSups[0] = splitSup;
		newInfs[1] = splitInf;
		newSups[1] = sup;
		return { 2, continuous };
	}

	newInfs[0] = inf;
	newSups[0] = sup;
	return { 1, continuous };
}

/// Returns the number of segments, and if the range was continuous
static inline std::pair<size_t, bool> ModSingle(double* newInfs, double* newSups, double xInf, double yInf, double xSup, double ySup)
{
	if (yInf >= 0) return ModSingleYPos(newInfs, newSups, xInf, yInf, xSup, ySup);
	if (ySup > 0)
	{
		double negInfs[2], negSups[2], posInfs[2], posSups[2];
		auto [negNum, _1] = ModSingle(negInfs, negSups, xInf, yInf, xSup, 0);
		auto [posNum, _2] = ModSingle(posInfs, posSups, xInf, 0, xSup, ySup);

		if (negNum + posNum == 2)
		{
			if (negSups[0] == 0 && posInfs[0] == 0)
			{
				newInfs[0] = negInfs[0];
				newSups[0] = posSups[0];
				return { 1, false };
			}

			newInfs[0] = negInfs[0];
			newSups[0] = negSups[0];
			newInfs[1] = negInfs[1];
			newSups[1] = negSups[1];
			return { 2, false };
		}

		if (posNum == 2)
		{
			newInfs[0] = negInfs[0];
			newSups[0] = posSups[0];
			newInfs[1] = posInfs[1];
			newSups[1] = posSups[1];
			return { 2, false };
		}

		newInfs[0] = negInfs[0];
		newSups[0] = negSups[0];
		newInfs[1] = negInfs[1];
		newSups[1] = posSups[0];
		return { 2, false };
	}

	double infs[2], sups[2];
	auto [num, cont] = ModSingleYPos(infs, sups, -xSup, -ySup, -xInf, -yInf);
	for (size_t i = 0; i < num; i++)
	{
		newInfs[i] = -sups[num - i - 1];
		newSups[i] = -infs[num - i - 1];
	}

	return { num, cont };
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
			auto [splitNum, cont] = ModSingle(newInfsMem + writeIdx, newSupsMem + writeIdx, xInf, yInf, xSup, ySup);

			// Property tracking
			newAllCont &= cont;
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
		newInfs[i] = PrevN<3>(_mm256_loadu_pd(newInfsMem + i * 4));
		newSups[i] = NextN<3>(_mm256_loadu_pd(newSupsMem + i * 4));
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

	// Calculate mods
	__m256d infMods, supMods;
	UnaryInterleave(ModFixedYSimd{ y }, &infMods, &supMods, x.infs, x.sups, x.intNum);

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

Interval modx0(const Interval& y)
{
	Trinary newDef = y.Def();
	Trinary def{	SIZED_ALL(IntervalEquals(y.infs, y.sups, 0), y.intNum),
					SIZED_ANY(IntervalContains(y.infs, y.sups, 0), y.intNum) };
	newDef &= !def;
	return Interval{ 0, 0, newDef, y.allCont };
}

Interval mod(double x, const Interval& y)
{
	HANDLE_EMPTY(y);
	if (x == 0) return modx0(y);

	// Constants
	__m256d zero = _mm256_setzero_pd();
	__m256d one = _mm256_set1_pd(1.0);
	__m256d two = _mm256_set1_pd(2.0);
	__m256d infinity = _mm256_set1_pd(INFINITY);
	__m256d negInfinity = _mm256_set1_pd(-INFINITY);

	// For negative x, swap the infs and sups
	__m256d yInfs = y.infs;
	__m256d ySups = y.sups;
	if (x < 0) std::swap(yInfs, ySups);
	__m256d flippedYInfs = yInfs;
	__m256d flippedYSups = ySups;
	if (x < 0)
	{
		flippedYInfs = _mm256_sub_pd(zero, flippedYInfs);
		flippedYSups = _mm256_sub_pd(zero, flippedYSups);
	}

	// Compute mods
	__m256d infMods, supMods;
	UnaryInterleave(ModFixedXSimd{ x }, &infMods, &supMods, yInfs, ySups, y.intNum);

	// Calculate number of segments
	__m256d xPack = _mm256_set1_pd(x);
	__m256d infSeg, supSeg;
	UnaryInterleave([xPack](__m256d p) { return DivFloor(xPack, p); }, &infSeg, &supSeg, yInfs, ySups, y.intNum);
	__m256d numSegm1 = Abs(_mm256_sub_pd(infSeg, supSeg));

	// Non-continuous intervals
	__m256d infs, splitSups, splitInfs, sups;
	{
		// Calculate divisions
		__m256d xDivInfSeg, xDivSupSegp1, xDivSupSegp2;
		if (y.intNum == 1)
		{
			__m256d denom = _mm256_blend_pd(infSeg, _mm256_broadcastsd_pd(_mm256_castpd256_pd128(supSeg)), 0b1110);
			denom = _mm256_add_pd(denom, _mm256_setr_pd(0, 1, 2, 0));
			__m256d packed = _mm256_div_pd(xPack, denom);
			xDivInfSeg = packed;
			xDivSupSegp1 = _mm256_permute4x64_pd(packed, 0b11'10'01'01);
			xDivSupSegp2 = _mm256_permute4x64_pd(packed, 0b11'10'01'10);
		}
		else
		{
			xDivInfSeg = _mm256_div_pd(xPack, infSeg);
			xDivSupSegp1 = _mm256_div_pd(xPack, _mm256_add_pd(supSeg, one));
			xDivSupSegp2 = _mm256_div_pd(xPack, _mm256_add_pd(supSeg, two));
		}

		// infs
		__m256d infOption = xDivInfSeg;
		infs = (x > 0) ? _mm256_min_pd(infOption, infMods) : _mm256_max_pd(infOption, infMods);
		infs = _mm256_and_pd(infs, _mm256_cmp_pd(flippedYInfs, zero, LESS));

		// sups
		sups = xDivSupSegp1;
		sups = _mm256_and_pd(sups, _mm256_cmp_pd(flippedYSups, zero, GREATER));

		// splitInfs
		splitInfs = _mm256_blendv_pd(infMods, supMods, _mm256_cmp_pd(flippedYSups, zero, GREATER));

		// splitSups
		splitSups = xDivSupSegp2;
		splitSups = _mm256_blendv_pd(splitSups, supMods, _mm256_cmp_pd(flippedYSups, zero, LESS));
		splitSups = _mm256_blendv_pd(splitSups, infMods, _mm256_and_pd(_mm256_cmp_pd(flippedYInfs, zero, GREATER), _mm256_cmp_pd(numSegm1, one, EQUAL)));
	}

	// Continuous intervals
	__m256d isContinuous = _mm256_cmp_pd(numSegm1, zero, EQUAL);
	{
		__m256d increasing = _mm256_cmp_pd(flippedYInfs, zero, LESS);
		__m256d cInfs = _mm256_blendv_pd(supMods, infMods, increasing);
		__m256d cSups = _mm256_blendv_pd(infMods, supMods, increasing);

		infs = _mm256_blendv_pd(infs, cInfs, isContinuous);
		sups = _mm256_blendv_pd(sups, cSups, isContinuous);
	}

	// Swap results back if x is negative
	if (x < 0)
	{
		std::swap(infs, sups);
		std::swap(splitSups, splitInfs);
	}

	// Property tracking
	__m256d defInfs = _mm256_or_pd(_mm256_cmp_pd(y.infs, zero, GREATER), _mm256_cmp_pd(y.sups, zero, LESS));
	__m256d defSups = _mm256_or_pd(_mm256_cmp_pd(y.infs, zero, NOT_EQUAL), _mm256_cmp_pd(y.sups, zero, NOT_EQUAL));
	std::array<Trinary, 4> yDef = PackToTrinaries(defInfs, defSups);
	yDef = Trinary::AndArray(yDef, y.def);
	bool newAllDef = y.allDef && SIZED_ALL(defInfs, y.intNum);
	bool newAllCont = y.allCont && SIZED_ALL(isContinuous, y.intNum);

	// Determine splitting intervals
	__m256d splits = _mm256_cmp_pd(splitSups, splitInfs, LESS);
	splits = _mm256_andnot_pd(isContinuous, splits);
	splits = _mm256_andnot_pd(_mm256_and_pd(_mm256_cmp_pd(flippedYSups, zero, LESS), _mm256_cmp_pd(numSegm1, one, GREATER)), splits);
	uint32_t splitMask = _mm256_movemask_pd(splits) & ((1 << y.intNum) - 1);

	// Combine results
	__m256d part0ContainsZero = (x > 0) ? _mm256_cmp_pd(y.sups, zero, GREATER) : _mm256_cmp_pd(y.infs, zero, GREATER);
	__m256d infsNotContainingZero = _mm256_blendv_pd(infs, splitInfs, part0ContainsZero);
	__m256d supsNotContainingZero = _mm256_blendv_pd(splitSups, sups, part0ContainsZero);
	
	// Non splitting intervals are considered "not containing zero" so they dont get merged
	infsNotContainingZero = _mm256_blendv_pd(infs, infsNotContainingZero, splits);
	supsNotContainingZero = _mm256_blendv_pd(sups, supsNotContainingZero, splits);

	// Copy to output
	__m256d newInfs[2], newSups[2];
	std::array<Trinary, 16> newDef;
	size_t newNum = y.intNum;
	newInfs[0] = infsNotContainingZero;
	newSups[0] = supsNotContainingZero;
	memcpy(newDef.data(), yDef.data(), 4);
	
	// Merge and insert split pieces that contain zero
	if (splitMask)
	{
		__m256d infsContainingZero = _mm256_blendv_pd(splitInfs, infs, part0ContainsZero);
		__m256d supsContainingZero = _mm256_blendv_pd(sups, splitSups, part0ContainsZero);

		infsContainingZero = _mm256_blendv_pd(infsContainingZero, infinity, isContinuous);
		supsContainingZero = _mm256_blendv_pd(supsContainingZero, negInfinity, isContinuous);

		double infContainingZero = HMin(infsContainingZero, y.intNum);
		double supContainingZero = HMax(supsContainingZero, y.intNum);
		Trinary splitDef = HAndOr(yDef, splitMask);

		EXTRACT(newInfs[y.intNum / 4], y.intNum % 4) = infContainingZero;
		EXTRACT(newSups[y.intNum / 4], y.intNum % 4) = supContainingZero;
		newDef[y.intNum] = splitDef;
		newNum++;
	}

	// Nudging
	for (size_t i = 0; i < (newNum + 3) / 4; i++)
	{
		newInfs[i] = PrevN<3>(newInfs[i]);
		newSups[i] = NextN<3>(newSups[i]);
	}

	return Reduce(newInfs, newSups, newDef, newAllDef, newAllCont, newNum);
} 

} // End namespace hotia

// NOLINTEND(readability-function-cognitive-complexity)