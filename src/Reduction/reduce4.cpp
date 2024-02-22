#include "reduce4.h"

#include "../Utility/unreachable.h"
#include "../Utility/broadcast.h"
#include "../Utility/macros.h"
#include "simdsort.h"
#include "PermutePair.h"

namespace hotia
{

using PermuteTable = std::array<PermutePair, 24>;
using IntTable = std::array<uint8_t, 24>;

consteval std::pair<PermuteTable, IntTable> GenerateLUT()
{
    PermuteTable lut{};
    IntTable sizes{};

    for (size_t infCount1 = 1; infCount1 <= 4; infCount1++)
    {
        for (size_t infCount2 = 2; infCount2 <= 4; infCount2++)
        {
            for (size_t infCount3 = 3; infCount3 <= 4; infCount3++)
            {
                // Invalid permutation
                if (infCount3 < infCount2 || infCount2 < infCount1) continue;

                // Pack inf-counts into array for ease of use
                std::array<size_t, 4> infCounts{ { infCount1, infCount2, infCount3, 4 } };

                PermuteControl infControl{}, supControl{};
                size_t writeIdx = 0;
                for (size_t supIdx = 0; supIdx < 3; supIdx++)
                {
                    if (infCounts[supIdx] == supIdx + 1)
                    {
                        // End of interval reached
                        supControl.Set(writeIdx, supIdx);
                        infControl.Set(writeIdx + 1, supIdx + 1);
                        writeIdx++;
                    }
                }

                // First inf is always invariant and final sup is always the original final sup
                infControl.Set(0, 0);
                supControl.Set(writeIdx, 3);

                size_t lutIdx = (infCount1 - 1) + (infCount2 - 2) * 4 + (infCount3 - 3) * 12;
                sizes[lutIdx] = (uint8_t)(writeIdx + 1);
                lut[lutIdx].infControl = infControl;
                lut[lutIdx].supControl = supControl;
            }
        }
    }

    return { lut, sizes };
}

template <size_t Pos, size_t Num>
inline size_t CountBelow(__m256d infs, __m256d sups)
{
    // Find all infs below the selected sup
    __m256d supRep = PackBroadcast<Pos>(sups);
    __m256d infsBelowMask = _mm256_cmp_pd(infs, supRep, LESS_EQUAL);

    // Convert to bitmask and trim to container size
    uint32_t infsBelowBitmask = _mm256_movemask_pd(infsBelowMask);
    if constexpr (Num < 4) infsBelowBitmask &= (1 << Num) - 1;

    // Count set bits
    return std::popcount(infsBelowBitmask);
}

template <size_t Num>
size_t IdentifyCaseIndex(__m256d infs, __m256d sups)
{
    size_t infsCount2 = 2, infsCount3 = 3;

    // Count infs below each sup
    size_t infsCount1 = CountBelow<0, Num>(infs, sups);
    if constexpr (Num > 2) infsCount2 = CountBelow<1, Num>(infs, sups);
    if constexpr (Num > 3) infsCount3 = CountBelow<2, Num>(infs, sups);

    // Convert counts to index
    size_t lutIdx = (infsCount1 - 1) + (infsCount2 - 2) * 4 + (infsCount3 - 3) * 12;

    return lutIdx;
}

static constexpr auto LUT = GenerateLUT();
template <size_t Num>
size_t ReduceValues(__m256d* infsOut, __m256d* supsOut, __m256d infs, __m256d sups)
{
    // Base case for Num == 1
    if constexpr (Num == 1)
    {
        *infsOut = infs;
        *supsOut = sups;
        return 1;
    }

    // Sort the endpoint arrays
    infs = SortSub4<Num>(infs);
    sups = SortSub4<Num>(sups);

    // Identify which case this is
    size_t lutIdx = IdentifyCaseIndex<Num>(infs, sups);

    // Use LUT to permute
    __m256i infPermute = _mm256_loadu_si256(LUT.first[lutIdx].infControl.Data());
    __m256i supPermute = _mm256_loadu_si256(LUT.first[lutIdx].supControl.Data());
    *infsOut = FLT_TO_DBL(_mm256_permutevar8x32_ps(DBL_TO_FLT(infs), infPermute));
    *supsOut = FLT_TO_DBL(_mm256_permutevar8x32_ps(DBL_TO_FLT(sups), supPermute));

    return LUT.second[lutIdx] - (4 - Num);
}

static inline size_t FindContainer(__m256d supPack, __m256d sups)
{
    __m256d supBelow = _mm256_cmp_pd(supPack, sups, LESS_EQUAL);
    uint32_t bitMask = _mm256_movemask_pd(supBelow);
    size_t idx = std::countr_zero(bitMask);
    return idx;
}

template <size_t Idx>
static inline void AddPropertiesOnce(uint32_t& seenMask, uint32_t& newDefInfs, uint32_t& newDefSups, uint32_t& newCont, __m256d supsRed, __m256d sups, Trinary def, Trinary cont)
{
    if (def == F) return;
    size_t destIdx = FindContainer(PackBroadcast<Idx>(sups), supsRed);

    uint32_t destMask = 0xff << destIdx * 8;

    // Convert def and cont to state
    uint32_t defState = def.State();
    uint32_t contState = cont.State();

    // Shift and prepare state
    defState <<= destIdx * 8;
    contState <<= destIdx * 8;
    contState |= ~destMask;

    // Merge with existing properties
    newDefInfs &= (defState | ~destMask);
    newDefSups |= defState;
    newCont &= contState;

    // Zero cont infs for repeated intervals
    const uint32_t fullInfZero = 0xfe'fe'fe'fe;
    uint32_t infZero = fullInfZero | ~seenMask | ~destMask;
    newCont &= infZero;
    seenMask |= destMask;
}

using TrinaryFour = std::array<Trinary, 4>;
template <size_t Num>
std::pair<TrinaryFour, TrinaryFour> CalculateProperties(__m256d supsRed, __m256d sups, const Trinary* def, const Trinary* cont)
{
    uint32_t newDefInfs = 0x01'01'01'01;
    uint32_t newDefSups = 0x00'00'00'00;
    uint32_t newCont = 0x03'03'03'03;
    uint32_t seenMask = 0x00'00'00'00;

    if constexpr (Num > 0)
        AddPropertiesOnce<0>(seenMask, newDefInfs, newDefSups, newCont, supsRed, sups, def[0], cont[0]);
    if constexpr (Num > 1)
        AddPropertiesOnce<1>(seenMask, newDefInfs, newDefSups, newCont, supsRed, sups, def[1], cont[1]);
    if constexpr (Num > 2)
        AddPropertiesOnce<2>(seenMask, newDefInfs, newDefSups, newCont, supsRed, sups, def[2], cont[2]);
    if constexpr (Num > 3)
        AddPropertiesOnce<3>(seenMask, newDefInfs, newDefSups, newCont, supsRed, sups, def[3], cont[3]);

    uint32_t newDef = (newDefInfs & 0x01'01'01'01) | (newDefSups & 0x02'02'02'02);

    // Move to arrays
    std::pair<TrinaryFour, TrinaryFour> ret;
    ret.first = std::bit_cast<TrinaryFour>(newDef);
    ret.second = std::bit_cast<TrinaryFour>(newCont);

    return ret;
}

template <size_t Num>
bool HasUndefined(const Trinary* def)
{
    uint32_t toInt = *(const uint32_t*)def;
    __m128i pack = _mm_set1_epi32(toInt);
    __m128i zero = _mm_setzero_si128();
    __m128i isZero = _mm_cmpeq_epi8(pack, zero);
    uint32_t zeroMask = _mm_movemask_epi8(isZero);
    return zeroMask & ((1 << Num) - 1);
}

template <size_t Num>
bool HasInfinity(__m256d pack)
{
    static constexpr double Infinity = std::numeric_limits<double>::infinity();
    __m256d infinityPack = _mm256_set1_pd(Infinity);
    __m256d isInf = _mm256_cmp_pd(pack, infinityPack, EQUAL);
    uint32_t eqMask = _mm256_movemask_pd(isInf);
    return eqMask & ((1 << Num) - 1);
}

void InsertInfinity(__m256d& pack, const Trinary* def)
{
    uint32_t defInt = *(const uint32_t*)def;
    __m128i defPack = _mm_set1_epi32(defInt);
    __m256i defExt = _mm256_cvtepi8_epi64(defPack);
    __m256i zero = _mm256_setzero_si256();
    __m256d isZero = INT_TO_DBL(_mm256_cmpeq_epi64(defExt, zero));

    static constexpr double Infinity = std::numeric_limits<double>::infinity();
    __m256d infinityPack = _mm256_set1_pd(Infinity);
    pack = _mm256_blendv_pd(pack, infinityPack, isZero);
}

template <size_t Num>
Interval Reduce4Fixed(__m256d infs, __m256d sups, const Trinary* def, const Trinary* cont)
{
    if constexpr (Num == 1)
    {
        if (def[0] == F) return Interval::Empty();
        TrinaryFour newDef = *(TrinaryFour*)def;
        TrinaryFour newCont = *(TrinaryFour*)cont;
        return Interval{ infs, sups, 1, newDef, newCont };
    }
    else
    {
        // Undefined handling
        bool hasUndefined = HasUndefined<Num>(def);
        bool hasInfinity = true;
        if (hasUndefined)
        {
            hasInfinity = HasInfinity<Num>(sups);
            InsertInfinity(infs, def);
            InsertInfinity(sups, def);
        }

        // Reduce Values
        __m256d infsRed, supsRed;
        size_t newNum = ReduceValues<Num>(&infsRed, &supsRed, infs, sups);

        // Calculate Properties
        auto [newDef, newCont] = CalculateProperties<Num>(supsRed, sups, def, cont);

        // Undefined handling continued
        if (!hasInfinity) newNum--;

        // Package into return value
        return Interval{ infsRed, supsRed, newNum, newDef, newCont };
    }
}

Interval Reduce4(__m256d infs, __m256d sups, const Trinary* def, const Trinary* cont, size_t num)
{
    switch (num)
    {
    case 1: return Reduce4Fixed<1>(infs, sups, def, cont);
    case 2: return Reduce4Fixed<2>(infs, sups, def, cont);
    case 3: return Reduce4Fixed<3>(infs, sups, def, cont);
    case 4: return Reduce4Fixed<4>(infs, sups, def, cont);
    default: unreachable;
    }
}

} // End namespace hotia