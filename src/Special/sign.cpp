#include "sign.h"

#include <limits>

#include "../Utility/macros.h"
#include "../Utility/extract.h"

namespace hotia
{

uint8_t ReduceAnd(__m256i p)
{
	__m256i shuf = _mm256_permute4x64_epi64(p, 0b00'00'11'10);
	__m256i and1 = _mm256_and_si256(p, shuf);
	shuf = _mm256_permute4x64_epi64(and1, 0b00'00'00'01);
	and1 = _mm256_and_si256(and1, shuf);
	return (uint8_t)EXTRACT(and1, 0);
}

uint8_t ReduceOr(__m256i p)
{
	__m256i shuf = _mm256_permute4x64_epi64(p, 0b00'00'11'10);
	__m256i or1 = _mm256_or_si256(p, shuf);
	shuf = _mm256_permute4x64_epi64(or1, 0b00'00'00'01);
	or1 = _mm256_or_si256(or1, shuf);
	return (uint8_t)EXTRACT(or1, 0);
}

Trinary MergeActive(__m256d mask, std::array<Trinary, 4> def)
{
	// Expand packed trinaries into __m256i
	__m128i defReg = _mm_set1_epi32(std::bit_cast<int32_t>(def));
	__m256i defPack = _mm256_cvtepu8_epi64(defReg);

	// Substitute AndOrInvariant for non-active intervals
	defPack = _mm256_blendv_epi8(_mm256_set1_epi64x(AndOrInvariant), defPack, DBL_TO_INT(mask));

	// Horizontally reduce with AndOr
	uint8_t anded = ReduceAnd(defPack);
	uint8_t ored = ReduceOr(defPack);
	return std::bit_cast<Trinary>((uint8_t)((anded & INFMASK) | (ored & SUPMASK)));
}

static constexpr uint64_t allOne = std::numeric_limits<uint64_t>::max();
static uint64_t containerSrc[8] = { allOne, allOne, allOne, allOne, 0, 0, 0, 0 };

Interval sign(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Identify intervals
	__m256d zero = _mm256_setzero_pd();
	__m256d hasNeg = _mm256_cmp_pd(x.infs, zero, LESS);
	__m256d hasPos = _mm256_cmp_pd(x.sups, zero, GREATER);

	// Find intervals containing zero
	__m256d hasZero = _mm256_cmp_pd(x.infs, zero, EQUAL);
	hasZero = _mm256_or_pd(hasZero, _mm256_cmp_pd(x.sups, zero, EQUAL));
	hasZero = _mm256_or_pd(hasZero, _mm256_and_pd(hasNeg, hasPos));

	// Trim to container size
	__m256d containerMask = _mm256_loadu_pd((double*)containerSrc + 4 - x.intNum);
	hasNeg = _mm256_and_pd(hasNeg, containerMask);
	hasPos = _mm256_and_pd(hasPos, containerMask);
	hasZero = _mm256_and_pd(hasZero, containerMask);

	// Merge def properties
	Trinary negDef = MergeActive(hasNeg, x.def);
	Trinary posDef = MergeActive(hasPos, x.def);
	Trinary zeroDef = MergeActive(hasZero, x.def);

	// Combine into final result
	__m256d newInfs, newSups;
	std::array<Trinary, 4> newDef;
	size_t writeIdx = 0;
	if (_mm256_movemask_pd(hasNeg))
	{
		EXTRACT(newInfs, writeIdx) = -1.0;
		EXTRACT(newSups, writeIdx) = -1.0;
		newDef[writeIdx] = negDef;
		writeIdx++;
	}
	if (_mm256_movemask_pd(hasZero))
	{
		EXTRACT(newInfs, writeIdx) = 0.0;
		EXTRACT(newSups, writeIdx) = 0.0;
		newDef[writeIdx] = zeroDef;
		writeIdx++;
	}
	if (_mm256_movemask_pd(hasPos))
	{
		EXTRACT(newInfs, writeIdx) = 1.0;
		EXTRACT(newSups, writeIdx) = 1.0;
		newDef[writeIdx] = posDef;
		writeIdx++;
	}

	bool allCont = x.allCont && (writeIdx <= 1);

	return Interval{ newInfs, newSups, writeIdx, newDef, x.allDef, allCont };
}

} // End namespace hotia