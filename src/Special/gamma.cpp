#include "gamma.h"

#include <limits>

#include "../Utility/macros.h"
#include "../Utility/extract.h"
#include "../Reduction/reduction.h"

#include "gammaturning.h"

namespace hotia
{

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
		double infGamma = std::tgamma(inf);
		double supGamma = std::tgamma(sup);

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
			Trinary gammaDef{ inf > 0, sup > 0 };
			newAllDef &= gammaDef.Inf();
			newDef[writeIdx] = x.def[i] && gammaDef;
			writeIdx++;
		}
		else
		{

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