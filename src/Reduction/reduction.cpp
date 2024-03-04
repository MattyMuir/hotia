#include "reduction.h"

#include <bit>
#include <iostream>

#include "../Utility/unreachable.h"
#include "../Utility/extract.h"
#include "../Utility/macros.h"
#include "simdsort.h"
#include "reduce4.h"

namespace hotia
{

static inline std::array<double, 16> StorePackArray(__m256d* arr)
{
	std::array<double, 16> ret;
	for (size_t i = 0; i < 4; i++)
		_mm256_storeu_pd(ret.data() + i * 4, arr[i]);
	return ret;
}

static inline size_t FindContainer(double sup, __m256d sups)
{
	__m256d supPack = _mm256_set1_pd(sup);
	__m256d supBelow = _mm256_cmp_pd(supPack, sups, LESS_EQUAL);
	uint32_t bitMask = _mm256_movemask_pd(supBelow);
	size_t idx = std::countr_zero(bitMask);
	return idx;
}

static inline std::pair<size_t, bool> ReduceValues(double* newInfs, double* newSups, const double* sortedInfs, const double* sortedSups, size_t num)
{
	if (num == 0) return { 0, false };

	bool lossyReduction = false;
	newInfs[0] = sortedInfs[0];
	size_t currentIdx = 0, infIdx = 1, supIdx = 0;
	while (infIdx < num)
	{
		double infHead = sortedInfs[infIdx];
		double supHead = sortedSups[supIdx];

		if (infHead <= supHead) infIdx++;
		else
		{
			// Supremum encountered
			supIdx++;
			if (infIdx == supIdx) // End of interval reached
			{
				// Add interval
				newSups[currentIdx] = supHead;
				currentIdx++;

				// Final slot has been filled, yet more infimums remain => lossy reduction
				if (currentIdx == 4)
				{
					currentIdx--;
					lossyReduction = true;
					break;
				}

				// Reset currentInterval
				newInfs[currentIdx] = infHead;
			}
		}
	}

	// Add last sup
	newSups[currentIdx] = sortedSups[num - 1];

	return { currentIdx + 1, lossyReduction };
}

static inline std::pair<std::array<Trinary, 4>, std::array<Trinary, 4>> CalculateProperties(const __m256d* sups,
	const double* newSups, const Trinary* def, const Trinary* cont, size_t num)
{
	uint32_t newDefInfs		= 0x01'01'01'01;
	uint32_t newDefSups		= 0x00'00'00'00;
	uint32_t newCont		= 0x03'03'03'03;
	uint32_t seenMask = 0x00'00'00'00;

	for (size_t sourceIdx = 0; sourceIdx < num; sourceIdx++)
	{
		if (def[sourceIdx] == F) continue;

		// Find containing interval
		double sup = ExtractFromArray(sups, sourceIdx);
		size_t destIdx = FindContainer(sup, _mm256_loadu_pd(newSups));

		uint32_t destMask = 0xff << destIdx * 8;

		// Load def and cont from memory
		uint32_t defState = def[sourceIdx].State();
		uint32_t contState = cont[sourceIdx].State();
		defState <<= destIdx * 8;
		contState <<= destIdx * 8;
		contState |= ~destMask;

		newDefInfs &= (defState | ~destMask);
		newDefSups |= defState;
		newCont &= contState;

		// Zero cont infs for repeated intervals
		const uint32_t fullInfZero = 0xfe'fe'fe'fe;
		uint32_t infZero = fullInfZero | ~seenMask | ~destMask;
		newCont &= infZero;
		seenMask |= destMask;
	}

	uint32_t newDef = (newDefInfs & 0x01'01'01'01) | (newDefSups & 0x02'02'02'02);

	// Move to arrays
	std::array<Trinary, 4> newDefArr = std::bit_cast<std::array<Trinary, 4>>(newDef);
	std::array<Trinary, 4> newContArr = std::bit_cast<std::array<Trinary, 4>>(newCont);

	return { newDefArr, newContArr };
}

uint32_t UndefinedNum(const Trinary* def, size_t num)
{
	__m128i defPack = _mm_loadu_si128((const __m128i*)def);
	__m128i zero = _mm_setzero_si128();
	__m128i hasZero = _mm_cmpeq_epi8(defPack, zero);
	uint32_t hasZeroMask = _mm_movemask_epi8(hasZero);
	uint32_t containerMask = (1 << num) - 1;
	return std::popcount(hasZeroMask & containerMask);
}

template <size_t PackNum>
bool HasInfinityFixed(const __m256d* arr, size_t remainder)
{
	// Prepare infinity pack
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d infinityPack = _mm256_set1_pd(Infinity);

	// Check full packs
	__m256d hasInfinity = _mm256_setzero_pd();
	for (size_t fullPack = 0; fullPack < PackNum - 1; fullPack++)
	{
		__m256d eqPack = _mm256_cmp_pd(arr[fullPack], infinityPack, EQUAL);
		hasInfinity = _mm256_or_pd(hasInfinity, eqPack);
	}

	// Final pack
	__m256d eqPack = _mm256_cmp_pd(arr[PackNum - 1], infinityPack, EQUAL);
	int32_t eqMask = _mm256_movemask_pd(eqPack);
	eqMask &= (1 << remainder) - 1;

	return _mm256_movemask_pd(hasInfinity) | eqMask;
}

bool HasInfinity(const __m256d* arr, size_t num)
{
	size_t remainder = num % 4;

	switch (num)
	{
	case 1:
	case 2:
	case 3:
	case 4:
		return HasInfinityFixed<1>(arr, remainder);
	case 5:
	case 6:
	case 7:
	case 8:
		return HasInfinityFixed<2>(arr, remainder);
	case 9:
	case 10:
	case 11:
	case 12:
		return HasInfinityFixed<3>(arr, remainder);
	case 13:
	case 14:
	case 15:
	case 16:
		return HasInfinityFixed<4>(arr, remainder);
	default: unreachable;
	}
}

void InsertInfinity(__m256d* arr, const uint8_t* def, size_t num)
{
	__m128i defPack = _mm_loadu_si128((__m128i*)def);
	__m128i defZero = _mm_cmpeq_epi8(defPack, _mm_setzero_si128());
	__m256i isZeroExt = _mm256_cvtepi8_epi64(defZero);

	// Prepare infinity pack
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d infinityPack = _mm256_set1_pd(Infinity);

	// Blending [0]
	arr[0] = _mm256_blendv_pd(arr[0], infinityPack, _mm256_castsi256_pd(isZeroExt));
	if (num <= 4) return;

	// Blending [1]
	defZero = _mm_castps_si128(_mm_permute_ps(_mm_castsi128_ps(defZero), 0b00'11'10'01));
	isZeroExt = _mm256_cvtepi8_epi64(defZero);
	arr[1] = _mm256_blendv_pd(arr[1], infinityPack, _mm256_castsi256_pd(isZeroExt));
	if (num <= 8) return;

	// Blending [2]
	defZero = _mm_castps_si128(_mm_permute_ps(_mm_castsi128_ps(defZero), 0b00'11'10'01));
	isZeroExt = _mm256_cvtepi8_epi64(defZero);
	arr[2] = _mm256_blendv_pd(arr[2], infinityPack, _mm256_castsi256_pd(isZeroExt));
	if (num <= 12) return;

	// Blending [3]
	defZero = _mm_castps_si128(_mm_permute_ps(_mm_castsi128_ps(defZero), 0b00'11'10'01));
	isZeroExt = _mm256_cvtepi8_epi64(defZero);
	arr[3] = _mm256_blendv_pd(arr[3], infinityPack, _mm256_castsi256_pd(isZeroExt));
}

Interval Reduce(__m256d* infs, __m256d* sups, const Trinary* def, const Trinary* cont, size_t num)
{
	// === Small Intervals ===
	if (num <= 4)
	{
		return Reduce4(infs[0], sups[0], def, cont, num);
	}

	// === Undefined Handling ===
	uint32_t undefinedNum = UndefinedNum(def, num);
	size_t definedNum = num - undefinedNum;
	bool hasInfinity = true;
	if (undefinedNum)
	{
		hasInfinity = HasInfinity(sups, num);
		InsertInfinity(infs, (const uint8_t*)def, num);
		InsertInfinity(sups, (const uint8_t*)def, num);
	}

	// == Sorting ==
	__m256d sortedInfsPacks[4];
	__m256d sortedSupsPacks[4];
	SimdSort(sortedInfsPacks, infs, num);
	SimdSort(sortedSupsPacks, sups, num);
	auto sortedInfs = StorePackArray(sortedInfsPacks);
	auto sortedSups = StorePackArray(sortedSupsPacks);

	// == Reduction ==
	double newInfs[4];
	double newSups[4];
	auto [newNum, lossyReduction] = ReduceValues(newInfs, newSups, sortedInfs.data(), sortedSups.data(), definedNum);

	// == Property Tracking ==
	auto [newDef, newCont] = CalculateProperties(sups, newSups, def, cont, num);
	if (lossyReduction) newCont[3] = F;

	// == Undefined Handling Continued ==
	//if (!hasInfinity) newNum--;

	// Return
	return { _mm256_loadu_pd(newInfs), _mm256_loadu_pd(newSups), newNum, newDef, newCont };
}

} // End namespace hotia