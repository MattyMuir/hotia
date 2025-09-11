// NOLINTBEGIN(readability-function-cognitive-complexity)

#include "atan2.h"

#include <variant>
#include <cassert>

#include "../Utility/macros.h"
#include "../Utility/constants.h"
#include "../Utility/extract.h"
#include "../Utility/nudge.h"
#include "../Utility/horizontal.h"
#include "../Utility/domain.h"
#include "../Utility/compress.h"
#include "../Sleef/hotiasleef.h"
#include "../Reduction/reduction.h"
#include "../Reduction/prereduction.h"
#include "../Interleave/interleave.h"

#define BOOL(u8) ((u8) & 1)

namespace hotia
{

struct Atan2FixedXSimd
{
	Atan2FixedXSimd(double x)
		: xPack(_mm256_set1_pd(x)) {}

	__m256d operator()(__m256d y) const
	{
		return Sleef_atan2d4_u35avx2(xPack, y);
	}

	__m256d xPack;
};

struct Atan2FixedYSimd
{
	Atan2FixedYSimd(double y)
		: yPack(_mm256_set1_pd(y)) {}

	__m256d operator()(__m256d x) const
	{
		return Sleef_atan2d4_u35avx2(x, yPack);
	}

	__m256d yPack;
};

class ComputeBuffer
{
public:
	void Push(double x, double y, double* dest, bool isInf)
	{
		xs[writeIdx] = x;
		ys[writeIdx] = y;
		dests[writeIdx] = dest;
		isInfs[writeIdx] = isInf;

		if (++writeIdx == 4) Flush();
	}

	void Flush()
	{
		// Buffer is empty, no evaluations needed
		if (!writeIdx) return;

		// Evaluate atan2
		__m256d xPack = _mm256_loadu_pd(xs.data());
		__m256d yPack = _mm256_loadu_pd(ys.data());
		__m256d res = Sleef_atan2d4_u35avx2(xPack, yPack);

		// Nudging
		__m256d isInfMask = BoolsToMask(isInfs);
		__m256d nudgedPrev = _mm256_setzero_pd();
		__m256d nudgedNext = _mm256_setzero_pd();
		if (SIZED_ANY(isInfMask, writeIdx)) nudgedPrev = PrevN<3>(res);
		if (SIZED_ANY(NOT(isInfMask), writeIdx)) nudgedNext = NextN<3>(res);
		res = _mm256_blendv_pd(nudgedNext, nudgedPrev, isInfMask);

		// Store results back to their destination pointers
		STORE(res);
		for (size_t i = 0; i < writeIdx; i++)
			*dests[i] = resMem[i];

		// Reset write index
		writeIdx = 0;
	}

protected:
	std::array<double, 4> xs{ 1, 1, 1, 1 }, ys{ 1, 1, 1, 1 };
	std::array<double*, 4> dests;
	std::array<bool, 4> isInfs;
	size_t writeIdx = 0;

	static __m256d BoolsToMask(std::array<bool, 4> arr)
	{
		uint32_t arrPunn = std::bit_cast<uint32_t>(arr);
		arrPunn <<= 7;
		__m128i boolPack = _mm_cvtsi32_si128(arrPunn);
		__m256i boolPackExt = _mm256_cvtepi8_epi64(boolPack);
		return _mm256_castsi256_pd(boolPackExt);
	}
};

class ValueBuffer
{
protected:
	struct Value
	{
		bool isConstant;
		std::variant<double, std::pair<double, double>> value;
	};

public:
	void PushInf(double constant)			{ infs[infWriteIdx++] = Value{ true, constant }; };
	void PushInf(double xArg, double yArg)	{ infs[infWriteIdx++] = Value{ false, std::make_pair(xArg, yArg) }; };
	void PushSup(double constant)			{ sups[supWriteIdx++] = Value{ true, constant }; };
	void PushSup(double xArg, double yArg)	{ sups[supWriteIdx++] = Value{ false, std::make_pair(xArg, yArg) }; };

	void Serialize(double* infsOut, double* supsOut) const
	{
		assert(infWriteIdx == supWriteIdx);
		ComputeBuffer compute;

		// Push infs into compute buffer
		for (size_t i = 0; i < infWriteIdx; i++)
		{
			if (infs[i].isConstant)
				infsOut[i] = std::get<double>(infs[i].value);
			else
			{
				auto [x, y] = std::get<std::pair<double, double>>(infs[i].value);
				compute.Push(x, y, infsOut + i, true);
			}
		}

		// Push sups into compute buffer
		for (size_t i = 0; i < supWriteIdx; i++)
		{
			if (sups[i].isConstant)
				supsOut[i] = std::get<double>(sups[i].value);
			else
			{
				auto [x, y] = std::get<std::pair<double, double>>(sups[i].value);
				compute.Push(x, y, supsOut + i, false);
			}
		}

		// Flush buffer if it has any remaining values
		compute.Flush();
	}

protected:
	size_t infWriteIdx = 0, supWriteIdx = 0;
	std::array<Value, 16> infs, sups;
};

Interval atan2(const Interval& x, const Interval& y)
{
	HANDLE_EMPTY2(x, y);
	DISPATCH_SCALAR2(atan2, x, y);

	// Pre reduction
	Interval newX = x;
	Interval newY = y;
	PreReduction(newX, newY);

	// Property tracking
	std::array<Trinary, 16> newDef;
	bool newAllDef = x.allDef && y.allDef;
	bool newAllCont = x.allCont && y.allCont;
	size_t writeIdx = 0;

	ValueBuffer valueBuf;
	for (size_t yIdx = 0; yIdx < newY.intNum; yIdx++)
	{
		for (size_t xIdx = 0; xIdx < newX.intNum; xIdx++)
		{
			double xInf = EXTRACT(newX.infs, xIdx);
			double xSup = EXTRACT(newX.sups, xIdx);
			double yInf = EXTRACT(newY.infs, yIdx);
			double ySup = EXTRACT(newY.sups, yIdx);

			// === START OF AUTO-GENERATED CODE ===
			uint8_t xinflt = xInf < 0;
			uint8_t xinfgt = xInf > 0;
			uint8_t xsuplt = xSup < 0;
			uint8_t xsupgt = xSup > 0;
			uint8_t yinflt = yInf < 0;
			uint8_t yinfgt = yInf > 0;
			uint8_t ysuplt = ySup < 0;
			uint8_t ysupgt = ySup > 0;
			uint8_t hasPart0 = (xinflt | xsupgt | yinflt | ysupgt);
			uint8_t hasPart1 = ((xinflt & ~xsuplt & yinflt & ~ysupgt) | (xinflt & xsupgt & ~ysupgt) | (~xsuplt & ~xsupgt & yinflt & ysupgt));
			if (BOOL(~hasPart0)) goto propertyTracking;
			// Part 0 Inf
			if (BOOL((xinfgt & ysupgt))) valueBuf.PushInf(xInf, ySup);
			else if (BOOL((xinflt & yinfgt))) valueBuf.PushInf(xInf, yInf);
			else if (BOOL((xinflt & ~yinflt))) valueBuf.PushInf(-PI_HALF_UP);
			else if (BOOL(xsuplt)) valueBuf.PushInf(xSup, yInf);
			else if (BOOL(xinflt)) valueBuf.PushInf(-PI_UP);
			else if (BOOL(ysupgt)) valueBuf.PushInf(0);
			else if (BOOL(~xsupgt)) valueBuf.PushInf(PI_DOWN);
			else if (BOOL(ysuplt)) valueBuf.PushInf(xSup, ySup);
			else if (BOOL(1)) valueBuf.PushInf(PI_HALF_DOWN);
			// Part 0 Sup
			if (BOOL((xsuplt & ysupgt))) valueBuf.PushSup(xSup, ySup);
			else if (BOOL((xinflt & ysuplt))) valueBuf.PushSup(xInf, ySup);
			else if (BOOL((xinflt & ~ysupgt))) valueBuf.PushSup(-PI_HALF_DOWN);
			else if (BOOL((xinfgt & yinflt))) valueBuf.PushSup(xInf, yInf);
			else if (BOOL((xsupgt & yinfgt))) valueBuf.PushSup(xSup, yInf);
			else if (BOOL((xsupgt & ~yinflt))) valueBuf.PushSup(PI_HALF_UP);
			else if (BOOL((xsupgt | ~ysupgt))) valueBuf.PushSup(PI_UP);
			else if (BOOL(1)) valueBuf.PushSup(0);
			if (BOOL(~hasPart1)) goto propertyTracking;
			// Part 1 Inf
			if (BOOL(~xsupgt)) valueBuf.PushInf(PI_DOWN);
			else if (BOOL(ysuplt)) valueBuf.PushInf(xSup, ySup);
			else if (BOOL(1)) valueBuf.PushInf(PI_HALF_DOWN);
			// Part 1 Sup
			if (BOOL(~yinflt)) valueBuf.PushSup(PI_HALF_UP);
			else if (BOOL(1)) valueBuf.PushSup(PI_UP);
			// === END OF AUTO-GENERATED CODE ===

		propertyTracking:
			Trinary def = newX.def[xIdx] && newY.def[yIdx];
			if (xInf <= 0 && xSup >= 0 && yInf <= 0 && ySup >= 0) { def &= TF; newAllDef = false; }
			if (xInf == 0 && xSup == 0 && yInf == 0 && ySup == 0) { def = F; newAllDef = false; }
			if (xInf < 0 && yInf < 0 && ySup >= 0) newAllCont = false;

			if (BOOL(hasPart0)) newDef[writeIdx++] = def;
			if (BOOL(hasPart1)) newDef[writeIdx++] = def;
		}
	}

	if (writeIdx == 0) return Interval::Empty();

	// Serialize value buffer
	double newInfsMem[16], newSupsMem[16];
	valueBuf.Serialize(newInfsMem, newSupsMem);

	// Load to packs
	__m256d newInfs[4], newSups[4];
	for (size_t i = 0; i < 4; i++)
	{
		newInfs[i] = _mm256_loadu_pd(newInfsMem + i * 4);
		newSups[i] = _mm256_loadu_pd(newSupsMem + i * 4);
	}

	return Reduce(newInfs, newSups, newDef, newAllDef, newAllCont, writeIdx);
}

Interval atan2x0(const Interval& y)
{
	// Identify which intervals have pos and neg
	__m256d zero = _mm256_setzero_pd();
	__m256d hasNeg = _mm256_cmp_pd(y.infs, zero, LESS);
	__m256d hasPos = _mm256_cmp_pd(y.sups, zero, GREATER);

	// Trim to container size
	uint32_t hasNegMask = _mm256_movemask_pd(hasNeg) & ((1 << y.intNum) - 1);
	uint32_t hasPosMask = _mm256_movemask_pd(hasPos) & ((1 << y.intNum) - 1);

	// Merge def properties
	Trinary negDef = HAndOr(y.def, hasNegMask);
	Trinary posDef = HAndOr(y.def, hasPosMask);

	// Combine into final result
	std::array<double, 4> newInfs, newSups;
	std::array<Trinary, 4> newDef;
	size_t writeIdx = 0;
	if (hasPosMask)
	{
		newInfs[writeIdx] = 0.0;
		newSups[writeIdx] = 0.0;
		newDef[writeIdx] = posDef;
		writeIdx++;
	}
	if (hasNegMask)
	{
		newInfs[writeIdx] = PI_DOWN;
		newSups[writeIdx] = PI_UP;
		newDef[writeIdx] = negDef;
		writeIdx++;
	}

	bool newAllCont = y.allCont && (writeIdx <= 1);
	bool newAllDef = y.allDef && !SIZED_ANY(IntervalContains(y.infs, y.sups, 0), y.intNum);
	return Interval{ _mm256_loadu_pd(newInfs.data()), _mm256_loadu_pd(newSups.data()), writeIdx, newDef, newAllDef, newAllCont };
}

Interval atan2(double x, const Interval& y)
{
	HANDLE_EMPTY(y);
	if (x == 0) return atan2x0(y);

	__m256d newInfs, newSups;
	UnaryInterleave(Atan2FixedXSimd{ x }, &newInfs, &newSups, y.infs, y.sups, y.intNum);

	if (x > 0) std::swap(newInfs, newSups);
	newInfs = PrevN<3>(newInfs);
	newSups = PrevN<3>(newSups);
	return Interval{ newInfs, newSups, y.intNum, y.def, y.allDef, y.allCont };
}

Interval atan2y0(const Interval& x)
{
	// Identify which intervals have pos and neg
	__m256d zero = _mm256_setzero_pd();
	__m256d hasNeg = _mm256_cmp_pd(x.infs, zero, LESS);
	__m256d hasPos = _mm256_cmp_pd(x.sups, zero, GREATER);

	// Trim to container size
	uint32_t hasNegMask = _mm256_movemask_pd(hasNeg) & ((1 << x.intNum) - 1);
	uint32_t hasPosMask = _mm256_movemask_pd(hasPos) & ((1 << x.intNum) - 1);

	// Merge def properties
	Trinary negDef = HAndOr(x.def, hasNegMask);
	Trinary posDef = HAndOr(x.def, hasPosMask);

	// Combine into final result
	std::array<double, 4> newInfs, newSups;
	std::array<Trinary, 4> newDef;
	size_t writeIdx = 0;
	if (hasNegMask)
	{
		newInfs[writeIdx] = -PI_HALF_UP;
		newSups[writeIdx] = -PI_HALF_DOWN;
		newDef[writeIdx] = negDef;
		writeIdx++;
	}
	if (hasPosMask)
	{
		newInfs[writeIdx] = PI_HALF_DOWN;
		newSups[writeIdx] = PI_HALF_UP;
		newDef[writeIdx] = posDef;
		writeIdx++;
	}

	bool newAllCont = x.allCont && (writeIdx <= 1);
	bool newAllDef = x.allDef && !SIZED_ANY(IntervalContains(x.infs, x.sups, 0), x.intNum);
	return Interval{ _mm256_loadu_pd(newInfs.data()), _mm256_loadu_pd(newSups.data()), writeIdx, newDef, newAllDef, newAllCont };
}

Interval atan2ypos(const Interval& x, double y)
{
	__m256d newInfs, newSups;
	UnaryInterleave(Atan2FixedYSimd{ y }, &newInfs, &newSups, x.infs, x.sups, x.intNum);

	newInfs = PrevN<3>(newInfs);
	newSups = NextN<3>(newSups);
	return Interval{ newInfs, newSups, x.intNum, x.def, x.allDef, x.allCont };
}

Interval atan2yneg(const Interval& x, double y)
{
	// Determine splitting intervals
	__m256d zero = _mm256_setzero_pd();
	__m256d splitting = _mm256_and_pd(_mm256_cmp_pd(x.infs, zero, LESS), _mm256_cmp_pd(x.sups, zero, GREATER_EQUAL));
	splitting = _mm256_and_pd(splitting, ContainerMask(x.intNum));
	uint32_t noSplitMask = ~_mm256_movemask_pd(splitting) & ((1 << x.intNum) - 1);
	uint32_t noSplitNum = std::popcount(noSplitMask);

	// Calculate atans and nudge
	__m256d infAtans, supAtans;
	UnaryInterleave(Atan2FixedYSimd{ y }, &infAtans, &supAtans, x.infs, x.sups, x.intNum);
	infAtans = NextN<3>(infAtans);
	supAtans = PrevN<3>(supAtans);

	// Calculate bounds of non splitting intervals
	__m256d newInfs, newSups;
	std::array<Trinary, 4> newDef;
	CompressInterval(&newSups, &newInfs, &newDef, infAtans, supAtans, x.def, noSplitMask);
	if (noSplitNum == 3 && ANY(splitting))
	{
		ThreeReduce(newInfs, newSups, newDef);
		noSplitNum = 2;
	}

	// Calculate bounds of splitting intervals
	double splitInf = HMin(_mm256_blendv_pd(_mm256_set1_pd(INFINITY), supAtans, splitting));
	double splitSup = HMax(_mm256_blendv_pd(_mm256_set1_pd(-INFINITY), infAtans, splitting));
	Trinary splitDef = HAndOr(x.def, splitting);

	// Insert splitting intervals into results
	size_t newNum = noSplitNum;
	if (ANY(splitting))
	{
		EXTRACT(newInfs, newNum) = -PI_UP;
		EXTRACT(newSups, newNum) = splitSup;
		EXTRACT(newInfs, newNum + 1) = splitInf;
		EXTRACT(newSups, newNum + 1) = PI_UP;

		newDef[newNum] = splitDef;
		newDef[newNum + 1] = splitDef;

		newNum += 2;
	}

	bool newAllCont = x.allCont && NONE(splitting);
	return Interval{ newInfs, newSups, newNum, newDef, x.allDef, newAllCont };
}

Interval atan2(const Interval& x, double y)
{
	HANDLE_EMPTY(x);
	if (y == 0) return atan2y0(x);
	if (y < 0) return atan2yneg(x, y);
	return atan2ypos(x, y);
}

} // End namespace hotia
// NOLINTEND(readability-function-cognitive-complexity)