#pragma once
#include "../Interval/Interval.h"
#include "../Utility/macros.h"
#include "../Utility/extract.h"
#include "../Utility/broadcast.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

// Returns a mask with the first writeIdx bytes zeroed out
static inline uint32_t InsertByteMask(size_t writeIdx)
{
    return 0xff'ff'ff'ff << (writeIdx * 8);
}

static inline __m256d BytesToPack(uint32_t byteMask)
{
    __m128i bytes = _mm_cvtsi32_si128(byteMask);
    __m256i bytesExt = _mm256_cvtepi8_epi64(bytes);
    return _mm256_castsi256_pd(bytesExt);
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

static inline double HSum(__m256d x, size_t num)
{
    // Blend zero into inactive slots
    __m256d zero = _mm256_setzero_pd();
    x = _mm256_blendv_pd(x, zero, BytesToPack(InsertByteMask(num)));

    // Horizontally sum
    return HSum(x);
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

template <size_t Idx>
uint32_t Extract(__m128i p)
{
    __m128i shuf = _mm_castps_si128(_mm_permute_ps(_mm_castsi128_ps(p), GetRepPermute<Idx>()));
    return _mm_cvtsi128_si32(shuf);
}

template <size_t SrcIdx>
void InsertDef(uint32_t& newDef, uint32_t allDef, uint32_t insertMask)
{
    newDef &= ~insertMask;

    // Broadcast def src
    uint32_t defRep = (allDef >> (SrcIdx * 8)) & 0xff;
    defRep = defRep + (defRep << 8) + (defRep << 16) + (defRep << 24);

    newDef |= defRep & insertMask;
}

// Assumes (infs, sups) form ordered, non-overlapping integer intervals
inline Interval PerfectRound(__m256d infs, size_t num, __m256d dels, uint32_t def, bool allDef, bool allCont)
{
    // Convert dels
    __m128i intDels = _mm256_cvtpd_epi32(dels);

    // Prepare variables
    __m256d newInfs, range;
    size_t writeIdx = 0;
    uint32_t newDef, insertMask;

    // Interval 0
    range = GetShiftedRange<0>(infs, 0);
    newInfs = range;
    InsertDef<0>(newDef, def, 0xff'ff'ff'ff);
    writeIdx += Extract<0>(intDels);
    if (num < 2) goto end;

    // Interval 1
    range = GetShiftedRange<1>(infs, writeIdx);
    insertMask = InsertByteMask(writeIdx);
    newInfs = _mm256_blendv_pd(newInfs, range, BytesToPack(insertMask));
    InsertDef<1>(newDef, def, insertMask);
    writeIdx += Extract<1>(intDels);
    if (num < 3) goto end;

    // Interval 2
    range = GetShiftedRange<2>(infs, writeIdx);
    insertMask = InsertByteMask(writeIdx);
    newInfs = _mm256_blendv_pd(newInfs, range, BytesToPack(insertMask));
    InsertDef<2>(newDef, def, insertMask);
    writeIdx += Extract<2>(intDels);
    if (num < 4) goto end;

    // Interval 3
    range = GetShiftedRange<3>(infs, writeIdx);
    insertMask = InsertByteMask(writeIdx);
    newInfs = _mm256_blendv_pd(newInfs, range, BytesToPack(insertMask));
    InsertDef<3>(newDef, def, insertMask);
    writeIdx += Extract<3>(intDels);

end:
    std::array<Trinary, 4> newDefArr = std::bit_cast<std::array<Trinary, 4>>(newDef);
    return Interval{ newInfs, newInfs, writeIdx, newDefArr, allDef, allCont };
}

template <typename RoundOp>
Interval DoRound(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Round the infs and sups then reduce
    __m256d roundedInfs = RoundOp{}(x.infs);
    __m256d roundedSups = RoundOp{}(x.sups);
	Interval reduced = Reduce4(roundedInfs, roundedSups, x.def.data(), x.allDef, x.allCont, x.intNum);
	HANDLE_EMPTY(reduced);

	// Compute dels
	__m256d one = _mm256_set1_pd(1.0);
	__m256d dels = _mm256_sub_pd(reduced.sups, reduced.infs);
	dels = _mm256_add_pd(dels, one);

	double totalSplitNum = HSum(dels, reduced.intNum);
	bool newAllCont = reduced.allCont && (totalSplitNum <= 1);
	if (totalSplitNum <= 4)
	{
		// Perfect round is possible
		return PerfectRound(reduced.infs, reduced.intNum, dels, std::bit_cast<uint32_t>(reduced.def), reduced.allDef, newAllCont);
	}
	else
	{
		// Imperfect round must be performed
        reduced.allCont = newAllCont;
        return reduced;
    }
}
} // End namespace hotia