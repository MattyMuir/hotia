#include "gamma.h"

#include <limits>

#define SLEEF_STATIC_LIBS
#include <sleef.h>

#include "../Utility/macros.h"
#include "../Utility/extract.h"
#include "../Utility/nudge.h"
#include "../Reduction/reduce4.h"
#include "../Reduction/reduction.h"
#include "../Unary/interleave.h"
#include "../Utility/domain.h"

#include "gammaturning.h"

namespace hotia
{

struct GammaSimd
{
	__m256d operator()(__m256d x) const
	{
		return Sleef_tgammad4_u10avx2(x);
	}
};

bool IsPole(double x)
{
	return (x == std::round(x)) && (x <= 0);
}

Trinary IntervalDef(double inf, double sup)
{
	bool infPole = IsPole(inf);
	bool supPole = IsPole(sup);
	bool containsPole = (std::ceil(inf) != std::ceil(sup)) && (inf <= 0.0);

	bool defInf = !(infPole || supPole || containsPole);
	bool defSup = !infPole || (inf != sup);
	
	return Trinary{ defInf, defSup };
}

bool ContainsTurning(double inf, double sup, int64_t turnIdx)
{
	double turnLow = GammaTurnXLow[turnIdx];
	double turnHigh = GammaTurnXHigh[turnIdx];
	return inf < turnHigh && sup > turnLow;
}

Interval gamma(const Interval& x)
{
	HANDLE_EMPTY(x);

	static constexpr double Infinity = std::numeric_limits<double>::infinity();

	double newInfs[8], newSups[8];
	std::array<Trinary, 16> newDef;
	bool newAllDef = x.allDef;
	bool newAllCont = x.allCont;
	size_t writeIdx = 0;
	for (size_t i = 0; i < x.intNum; i++)
	{
		double inf = EXTRACT(x.infs, i);
		double sup = EXTRACT(x.sups, i);

		// Deal with point interval
		if (inf == sup && IsPole(inf))
		{
			newDef[writeIdx] = F;
			newAllDef = false;
			writeIdx++;
			continue;
		}
		
		// Compute gamma of endpoints
		double infGamma, supGamma;
		if (IsPole(inf)) infGamma = (int64_t)(-inf) % 2 ? -Infinity : Infinity;
		else infGamma = std::tgamma(inf);

		if (IsPole(sup)) supGamma = (int64_t)(-sup) % 2 ? Infinity : -Infinity;
		else supGamma = std::tgamma(sup);

		Trinary intervalDef = IntervalDef(inf, sup);
		newAllDef &= intervalDef.Inf();

		if (inf >= 0.0)
		{
			// Interval completely positive
			if (inf == 0.0) infGamma = Infinity;
			double newInf = std::min(infGamma, supGamma);
			double newSup = std::max(infGamma, supGamma);
			if (inf < GammaPosMinXHigh && sup > GammaPosMinXLow)
				newInf = GammaPosMinY;

			// Write to output
			newInfs[writeIdx] = newInf;
			newSups[writeIdx] = newSup;
			newDef[writeIdx] = x.def[i] && intervalDef;
			writeIdx++;
		}
		else
		{
			int64_t infSegment = 1 - std::ceil(std::nextafter(inf, 0));
			int64_t supSegment = 1 - std::ceil(sup);

			// Clamp to be nonnegative
			infSegment = std::max(int64_t{ 0 }, infSegment);
			supSegment = std::max(int64_t{ 0 }, supSegment);

			if (infSegment == supSegment)
			{
				double newInf = std::min(infGamma, supGamma);
				double newSup = std::max(infGamma, supGamma);
				if (infSegment > GammaLargestSegment)
				{
					if (infSegment % 2 == 1)
						newSup = 0.0;
					else
						newInf = 0.0;
				}
				else if (inf < GammaTurnXHigh[infSegment] && sup > GammaTurnXLow[infSegment])
				{
					if (infSegment % 2 == 1)
						newSup = GammaTurnY[infSegment];
					else
						newInf = GammaTurnY[infSegment];
				}

				// Write to output
				newInfs[writeIdx] = newInf;
				newSups[writeIdx] = newSup;
				newDef[writeIdx] = x.def[i] && intervalDef;
				writeIdx++;
			}
			else // Splitting interval
			{
				// 5 candidates for the smallest positive value:
				// gamma(inf)
				// gamma(sup)
				// gammaTurnY[infSegment]
				// gammaTurnY[infSegment - 1]
				// gammaTurnY[infSegment - 2]
				double lowest = Infinity;

				if (infSegment > GammaLargestSegment)
				{
					lowest = 0.0;
					goto insert_pos;
				}

				if (infGamma > 0.0) lowest = infGamma;
				if (supGamma > 0.0) lowest = std::min(lowest, supGamma);
				if (infSegment % 2 == 0 && inf < GammaTurnXHigh[infSegment]) lowest = GammaTurnY[infSegment];
				if (infSegment % 2 == 1 && ContainsTurning(inf, sup, infSegment - 1)) lowest = std::min(lowest, GammaTurnY[infSegment - 1]);
				if (infSegment % 2 == 0 && ContainsTurning(inf, sup, infSegment - 2)) lowest = std::min(lowest, GammaTurnY[infSegment - 2]);

insert_pos:
				newInfs[writeIdx] = lowest;
				newSups[writeIdx] = Infinity;
				newDef[writeIdx] = x.def[i] && intervalDef;
				writeIdx++;

				// 5 candidates for the smallest negative value:
				// gamma(inf)
				// gamma(sup)
				// gammaTurnY[infSegment]
				// gammaTurnY[infSegment - 1]
				// gammaTurnY[infSegment - 2]
				double highest = -Infinity;

				if (infSegment > GammaLargestSegment)
				{
					highest = 0.0;
					goto insert_neg;
				}

				if (infGamma < 0.0) highest = infGamma;
				if (supGamma < 0.0) highest = std::max(highest, supGamma);
				if (infSegment % 2 == 1 && inf < GammaTurnXHigh[infSegment]) highest = GammaTurnY[infSegment];
				if (infSegment % 2 == 0 && ContainsTurning(inf, sup, infSegment - 1)) highest = std::max(highest, GammaTurnY[infSegment - 1]);
				if (infSegment % 2 == 1 && ContainsTurning(inf, sup, infSegment - 2) && infSegment >= 2) highest = std::max(highest, GammaTurnY[infSegment - 2]);

insert_neg:
				newInfs[writeIdx] = -Infinity;
				newSups[writeIdx] = highest;
				newDef[writeIdx] = x.def[i] && intervalDef;
				writeIdx++;
			}
		}
	}

	// Load to packs
	__m256d newInfsPacks[2], newSupsPacks[2];
	for (size_t i = 0; i < 2; i++)
	{
		newInfsPacks[i] = _mm256_loadu_pd(newInfs + i * 4);
		newSupsPacks[i] = _mm256_loadu_pd(newSups + i * 4);
	}

	return Reduce(newInfsPacks, newSupsPacks, newDef.data(), newAllDef, newAllCont, writeIdx);
}

static inline __m256d ClampSegments(__m256d seg)
{
	seg = _mm256_max_pd(seg, _mm256_setzero_pd());
	__m256d largestSeg = _mm256_set1_pd((double)GammaLargestSegment);
	seg = _mm256_min_pd(seg, largestSeg);
	return seg;
}

template <size_t Offset>
void LoadTurning(__m256d& turnX, __m256d& turnY, __m256d infSegments, size_t num)
{
	// Convert segments to integers
	__m128i segments = _mm256_cvtpd_epi32(infSegments);
	uint32_t segmentsMem[4];
	_mm_storeu_si128((__m128i*)segmentsMem, segments);

	// Load from LUT
	double turnXMem[4];
	double turnYMem[4];
	for (size_t i = 0; i < num; i++)
	{
		uint32_t seg = segmentsMem[i];
		turnXMem[i] = GammaTurnXLow[seg - Offset];
		turnYMem[i] = GammaTurnY[seg - Offset];
	}

	// Return
	turnX = _mm256_loadu_pd(turnXMem);
	turnY = _mm256_loadu_pd(turnYMem);
}

__m256d IsPole(__m256d x)
{
	__m256d rounded = _mm256_ceil_pd(x);
	__m256d isInteger = _mm256_cmp_pd(x, rounded, EQUAL);
	__m256d isNegative = _mm256_cmp_pd(x, _mm256_setzero_pd(), LESS_EQUAL);
	return _mm256_and_pd(isInteger, isNegative);
}

__m256d SegmentParity(__m256d seg)
{
	// Convert segments to integers
	__m128i segInt = _mm256_cvtpd_epi32(seg);

	// Move LSB (parity bit) to MSB
	__m128i isOdd = _mm_slli_epi32(segInt, 31);

	// Sign extend to 64 bit and cast to double
	return INT_TO_DBL(_mm256_cvtepi32_epi64(isOdd));
}

__m256d InsertPoles(__m256d isPole, __m256d y, __m256d parity)
{
	// Choose infinities based on endpoint parity
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	__m256d posInfinity = _mm256_set1_pd(Infinity);
	__m256d negInfinity = _mm256_set1_pd(-Infinity);
	__m256d poleValues = _mm256_blendv_pd(posInfinity, negInfinity, parity);

	// Blend in pole values for poles
	return _mm256_blendv_pd(y, poleValues, isPole);
}

__m256d HasTurning(__m256d infs, __m256d sups, __m256d turnX)
{
	__m256d infBelow = _mm256_cmp_pd(infs, turnX, LESS_EQUAL);
	__m256d supAbove = _mm256_cmp_pd(sups, turnX, GREATER);
	return _mm256_and_pd(infBelow, supAbove);
}

Interval gamma2(const Interval& x)
{
	HANDLE_EMPTY(x);

	// Calculate gamma of endpoints
	__m256d infGamma, supGamma;
	UnaryInterleave<GammaSimd>(&infGamma, &supGamma, x.infs, x.sups, x.intNum);

	// Calculate segments
	__m256d one = _mm256_set1_pd(1.0);
	__m256d infSegments = _mm256_sub_pd(one, _mm256_ceil_pd(Next(x.infs)));
	__m256d supSegments = _mm256_sub_pd(one, _mm256_ceil_pd(x.sups));

	// Clamp segments into range [0, GammaLargestSegment]
	infSegments = ClampSegments(infSegments);
	supSegments = ClampSegments(supSegments);

	// Update gammas with poles
	__m256d infParity = SegmentParity(infSegments);
	__m256d supParity = SegmentParity(supSegments);
	__m256d infPole = IsPole(x.infs);
	__m256d supPole = IsPole(x.sups);
	infGamma = InsertPoles(infPole, infGamma, infParity);
	supGamma = InsertPoles(supPole, supGamma, supParity);

	// Find splitting intervals
	__m256d splitting = _mm256_cmp_pd(infSegments, supSegments, NOT_EQUAL);

	// Determine def
	__m256d defInfs = NOT(_mm256_or_pd(_mm256_or_pd(infPole, supPole), splitting));
	__m256d defSups = NOT(_mm256_and_pd(infPole, _mm256_cmp_pd(x.infs, x.sups, EQUAL)));
	auto newDef = PackToTrinaries(defInfs, defSups);
	bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);

	if (SIZED_ANY(splitting, x.intNum)) // Has splitting intervals
	{
	}
	else // No Splitting intervals
	{
		// Compute initial newInfs and newSups
		__m256d newInfs = _mm256_min_pd(infGamma, supGamma);
		__m256d newSups = _mm256_max_pd(infGamma, supGamma);

		// Load turning points from LUT
		__m256d turnX, turnY;
		LoadTurning<0>(turnX, turnY, infSegments, x.intNum);

		// Blend in turning points
		__m256d hasTurning = HasTurning(x.infs, x.sups, turnX);
		__m256d hasNegTurning = _mm256_and_pd(infParity, hasTurning);
		__m256d hasPosTurning = _mm256_andnot_pd(infParity, hasTurning);

		newInfs = _mm256_blendv_pd(newInfs, turnY, hasPosTurning);
		newSups = _mm256_blendv_pd(newSups, turnY, hasNegTurning);

		return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
	}
}

} // End namespace hotia