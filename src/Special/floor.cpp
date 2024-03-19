#include "floor.h"

#include <bit>

#include "../Utility/macros.h"
#include "../Reduction/reduce4.h"
#include "../Unary/interleave.h"
#include "../Utility/extract.h"
#include "../Utility/broadcast.h"
#include "../Utility/nudge.h"

namespace hotia
{

struct FloorSimd
{
	__m256d operator()(__m256d x) const
	{
		//return Sleef_floord4_avx(x);

		return _mm256_floor_pd(x);
	}
};

Interval floor(const Interval& x)
{
	HANDLE_EMPTY(x);

	Interval reduced = Reduce4(x.infs, x.sups, x.def.data(), x.allDef, x.allCont, x.intNum);
	HANDLE_EMPTY(reduced);

	// Compute floors
	__m256d infFloors, supFloors;
	UnaryInterleave<FloorSimd>(&infFloors, &supFloors, reduced.infs, reduced.sups, reduced.intNum);
	STORE(infFloors);
	STORE(supFloors);

	std::array<Trinary, 4> newDef;
	bool allCont = reduced.allCont;
	double newInfs[4], newSups[4];
	size_t writeIdx = 0;
	for (size_t i = 0; i < reduced.intNum; i++)
	{
		double lower = infFloorsMem[i];
		double del = supFloorsMem[i] - infFloorsMem[i] + 1.0;
		if (!std::isfinite(del))
		{
			newInfs[writeIdx] = lower;
			newSups[writeIdx] = supFloorsMem[i];
			newDef[writeIdx] = reduced.def[i];
			writeIdx++;
			allCont = false;
			continue;
		}
		int64_t splitNum = (int64_t)del;
		if (splitNum > 1) allCont = false;

		while (writeIdx < 4 && splitNum > 0)
		{
			newInfs[writeIdx] = lower;
			newSups[writeIdx] = lower;
			newDef[writeIdx] = reduced.def[i];
			writeIdx++;
			splitNum--;
			lower += 1.0;
		}

		if (writeIdx == 4)
		{
			newSups[3] = supFloorsMem[reduced.intNum - 1];
			break;
		}
	}

	return Interval{ _mm256_loadu_pd(newInfs), _mm256_loadu_pd(newSups), writeIdx, newDef, reduced.allDef, allCont };
}

__m256d GetInsertMask(size_t writeIdx)
{
	// Create int mask
	uint32_t mask = 0xff'ff'ff'ff;
	mask <<= writeIdx * 8;

	// Convert to pack
	__m128i bytesPack = _mm_cvtsi32_si128(mask);
	__m256i intPack = _mm256_cvtepi8_epi64(bytesPack);
	return INT_TO_DBL(intPack);
}

__m256d FloorPack(__m256d x)
{
	double xMem[4];
	_mm256_storeu_pd(xMem, x);

	for (size_t i = 0; i < 4; i++)
		xMem[i] = std::floor(xMem[i]);

	return _mm256_loadu_pd(xMem);
}

template<size_t Idx>
__m256d GetShiftedRange(__m256d infFloors, size_t writeIdx)
{
	const __m256d iota = _mm256_setr_pd(0.0, 1.0, 2.0, 3.0);
	__m256d lower = PackBroadcast<Idx>(infFloors);
	__m256d range = _mm256_add_pd(lower, iota);
	__m256d writeIdxPack = _mm256_set1_pd((double)writeIdx);
	range = _mm256_sub_pd(range, writeIdxPack);
	return range;
}

Interval floor2(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Perform an initial reduction, primarily to ensure parts are ordered
	Interval reduced = Reduce4(x.infs, x.sups, x.def.data(), x.allDef, x.allCont, x.intNum);
	HANDLE_EMPTY(reduced);

	// Compute floors
	__m256d infFloors, supFloors;
	UnaryInterleave<FloorSimd>(&infFloors, &supFloors, reduced.infs, reduced.sups, reduced.intNum);

	// Compute dels
	__m256d one = _mm256_set1_pd(1.0);
	__m256d dels = _mm256_sub_pd(supFloors, infFloors);
	dels = _mm256_add_pd(dels, one);

	__m256d newInfs, newSups, lowerRep, range, writeIdxPack, insertMask;
	size_t writeIdx = 0;
	__m256d iota = _mm256_setr_pd(0.0, 1.0, 2.0, 3.0);

	// Interval 0
	range = GetShiftedRange<0>(infFloors, 0);

	newInfs = range;
	newSups = range;
	writeIdx += (size_t)EXTRACT(dels, 0);
	if (writeIdx >= 4) goto overfull;
	if (reduced.intNum < 2) goto finished;

	// Interval 1
	range = GetShiftedRange<1>(infFloors, writeIdx);

	insertMask = GetInsertMask(writeIdx);
	newInfs = _mm256_blendv_pd(newInfs, range, insertMask);
	newSups = _mm256_blendv_pd(newSups, range, insertMask);
	writeIdx += (size_t)EXTRACT(dels, 1);
	if (writeIdx >= 4) goto overfull;
	if (reduced.intNum < 3) goto finished;

	// Interval 2
	range = GetShiftedRange<2>(infFloors, writeIdx);

	insertMask = GetInsertMask(writeIdx);
	newInfs = _mm256_blendv_pd(newInfs, range, insertMask);
	newSups = _mm256_blendv_pd(newSups, range, insertMask);
	writeIdx += (size_t)EXTRACT(dels, 2);
	if (writeIdx >= 4) goto overfull;
	if (reduced.intNum < 4) goto finished;

	// Interval 3
	range = GetShiftedRange<3>(infFloors, writeIdx);

	insertMask = GetInsertMask(writeIdx);
	newInfs = _mm256_blendv_pd(newInfs, range, insertMask);
	newSups = _mm256_blendv_pd(newSups, range, insertMask);
	writeIdx += (size_t)EXTRACT(dels, 3);
	if (writeIdx >= 4) goto overfull;

overfull:
	EXTRACT(newSups, 3) = EXTRACT(supFloors, reduced.intNum - 1);
	writeIdx = 4;

finished:
	// Check if any intervals split
	__m256d didSplit = _mm256_cmp_pd(dels, one, GREATER);
	bool allCont = reduced.allCont;
	if (SIZED_ANY(didSplit, reduced.intNum)) allCont = false;

	std::array<Trinary, 4> def{ T, T, T, T };
	return Interval{ newInfs, newSups, writeIdx, def, x.allDef, allCont };
}

__m256d GetShiftedRange2(double infFloor, size_t writeIdx)
{
	const __m256d iota = _mm256_setr_pd(0.0, 1.0, 2.0, 3.0);

	__m256d range = _mm256_add_pd(iota, _mm256_set1_pd(infFloor));

	// Shift range by writeIdx
	__m256d writeIdxRep = _mm256_set1_pd((double)writeIdx);
	range = _mm256_sub_pd(range, writeIdxRep);
	return range;
}

Interval floor3(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Floor the infs and sups then reduce
	Interval reduced = Reduce4(_mm256_floor_pd(x.infs), _mm256_floor_pd(x.sups), x.def.data(), x.allDef, x.allCont, x.intNum);
	HANDLE_EMPTY(reduced);
	STOREN(reduced.infs, infFloors);
	STOREN(reduced.sups, supFloors);

	// Deal with [-inf, x] and [-inf, inf]
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	bool negInfinity = false;
	if (infFloorsMem[0] == -Infinity)
	{
		negInfinity = true;
		if (std::isfinite(supFloorsMem[0]))
		{
			infFloorsMem[0] = supFloorsMem[0] - 3;
		}
		else if (supFloorsMem[0] == Infinity)
		{
			infFloorsMem[0] = -1;
		}
	}

	// Compute dels
	__m256d one = _mm256_set1_pd(1.0);
	__m256d dels = _mm256_sub_pd(reduced.sups, reduced.infs);
	dels = _mm256_add_pd(dels, one);

	// Classify infinite and NaN dels
	dels = _mm256_blendv_pd(dels, _mm256_set1_pd(4.0), IsInfinity(dels)); // Replace infinite dels with 4.0
	dels = _mm256_blendv_pd(dels, _mm256_set1_pd(1.0), IsNaN(dels)); // Replace NaN dels with 1.0
	STORE(dels);

	// Merging
	__m256d newInfs, newSups;
	uint32_t newDef;
	size_t writeIdx = 0;

	if (reduced.intNum > 4) unreachable; // Tell compiler that intNum <= 4
	for (size_t i = 0; i < reduced.intNum; i++)
	{
		double infFloor = infFloorsMem[i];
		
		__m256d range = GetShiftedRange2(infFloor, writeIdx);
		__m256d insertMask = GetInsertMask(writeIdx);

		// Insert into newInfs, newSups
		newInfs = _mm256_blendv_pd(newInfs, range, insertMask);
		newSups = _mm256_blendv_pd(newSups, range, insertMask);

		size_t splitNum = (size_t)delsMem[i];

		// Update newDef
		uint8_t defState = reduced.def[i].State();
		uint32_t defRep = defState + (defState << 8) + (defState << 16) + (defState << 24);
		uint32_t mask = 0xff'ff'ff'ff << (writeIdx * 8);
		newDef &= ~mask;
		newDef |= (defRep & mask);

		// Increment writeIdx
		writeIdx += splitNum;

		// Check for full arr
		if (writeIdx >= 4)
		{
			EXTRACT(newSups, 3) = EXTRACT(reduced.sups, reduced.intNum - 1);
			writeIdx = 4;
			break;
		}
	}

	// Deal with -infinity
	if (negInfinity)
		EXTRACT(newInfs, 0) = -Infinity;

	// Check continuity
	__m256d didSplit = _mm256_cmp_pd(dels, one, GREATER);
	bool allCont = reduced.allCont && SIZED_NONE(didSplit, reduced.intNum);

	return Interval{ newInfs, newSups, writeIdx, std::bit_cast<std::array<Trinary, 4>>(newDef), reduced.allDef, allCont};
}

static inline __m256d ContainerMask(size_t num)
{
	uint32_t mask = 0xff'ff'ff'ff >> (num * 8);

	// Convert to pack
	__m128i bytes = _mm_cvtsi32_si128(mask);
	__m256i bytesExt = _mm256_cvtepi8_epi64(bytes);
	return INT_TO_DBL(bytesExt);
}

static inline double HSum(__m256d x)
{
	__m256d shuf, sum;
	shuf = _mm256_permute_pd(x, 0b0101);
	sum = _mm256_add_pd(x, shuf);
	shuf = _mm256_permute4x64_pd(sum, 0b00'00'00'10);
	sum = _mm256_add_pd(sum, shuf);
	return EXTRACT(sum, 0);
}

double HSum(__m256d x, size_t num)
{
	__m256d zero = _mm256_setzero_pd();

	x = _mm256_blendv_pd(zero, x, ContainerMask(num));
	return HSum(x);
}

Interval floor4(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Floor the infs and sups then reduce
	Interval reduced = Reduce4(_mm256_floor_pd(x.infs), _mm256_floor_pd(x.sups), x.def.data(), x.allDef, x.allCont, x.intNum);
	HANDLE_EMPTY(reduced);

	// Compute dels
	__m256d one = _mm256_set1_pd(1.0);
	__m256d dels = _mm256_sub_pd(reduced.sups, reduced.infs);
	dels = _mm256_add_pd(dels, one);

	double totalSplitNum = HSum(dels, reduced.intNum);
	if (totalSplitNum <= 4)
	{
		// Perfect floor is possible
	}
	else
	{
		// Imperfect floor must be performed
	}
}

} // End namespace hotia