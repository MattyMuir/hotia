#include "gamma.h"

#include <limits>

#include "../Utility/macros.h"
#include "../Utility/extract.h"
#include "../Reduction/reduction.h"

#include "gammaturning.h"

namespace hotia
{

bool IsPole(double x)
{
	return (x == std::round(x)) && (x <= 0);
}

Trinary IntervalDef(double inf, double sup)
{
	bool infPole = IsPole(inf);
	bool supPole = IsPole(sup);
	bool containsPole = (std::ceil(inf) != std::ceil(sup)) && (inf <= 0.0);

	bool defInf = !infPole && !supPole && !containsPole;
	bool defSup = !infPole || (inf != sup);
	return Trinary{ defInf, defSup };
}

bool ContainsTurning(double inf, double sup, int64_t turnIdx)
{
	double turnLow = gammaTurnXLow[turnIdx];
	double turnHigh = gammaTurnXHigh[turnIdx];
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
			if (inf < gammaPosMinXHigh && sup > gammaPosMinXLow)
				newInf = gammaPosMinY;

			// Write to output
			newInfs[writeIdx] = newInf;
			newSups[writeIdx] = newSup;
			newDef[writeIdx] = x.def[i] && intervalDef;
			writeIdx++;
		}
		else
		{
			int64_t infSegment = -std::ceil(std::nextafter(inf, 0));
			int64_t supSegment = -std::ceil(sup);

			if (infSegment == supSegment)
			{
				double turnXLow = gammaTurnXLow[infSegment];
				double turnXHigh = gammaTurnXHigh[infSegment];
				double turnY = gammaTurnY[infSegment];

				double newInf = std::min(infGamma, supGamma);
				double newSup = std::max(infGamma, supGamma);
				if (inf < turnXHigh && sup > turnXLow)
				{
					if (infSegment % 2 == 0)
						newSup = turnY;
					else
						newInf = turnY;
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
				if (infGamma > 0.0) lowest = infGamma;
				if (supGamma > 0.0) lowest = std::min(lowest, supGamma);
				if (infSegment % 2 && inf < gammaTurnXHigh[infSegment]) lowest = gammaTurnY[infSegment];
				if (infSegment % 2 == 0 && ContainsTurning(inf, sup, infSegment - 1)) lowest = std::min(lowest, gammaTurnY[infSegment - 1]);
				if (infSegment % 2 && ContainsTurning(inf, sup, infSegment - 2)) lowest = std::min(lowest, gammaTurnY[infSegment - 2]);

				newInfs[writeIdx] = lowest;
				newSups[writeIdx] = Infinity;
				newDef[writeIdx] = x.def[i];
				writeIdx++;

				// 5 candidates for the smallest negative value:
				// gamma(inf)
				// gamma(sup)
				// gammaTurnY[infSegment]
				// gammaTurnY[infSegment - 1]
				// gammaTurnY[infSegment - 2]
				double highest = -Infinity;
				if (infGamma < 0.0) highest = infGamma;
				if (supGamma < 0.0) highest = std::max(highest, supGamma);
				if (infSegment % 2 == 0 && inf < gammaTurnXHigh[infSegment]) highest = gammaTurnY[infSegment];
				if (infSegment % 2 && ContainsTurning(inf, sup, infSegment - 1)) highest = std::max(highest, gammaTurnY[infSegment - 1]);
				if (infSegment % 2 == 0 && ContainsTurning(inf, sup, infSegment - 2)) highest = std::max(highest, gammaTurnY[infSegment - 2]);

				newInfs[writeIdx] = -Infinity;
				newSups[writeIdx] = highest;
				newDef[writeIdx] = x.def[i];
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

} // End namespace hotia