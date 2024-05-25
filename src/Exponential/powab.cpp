#include "powab.h"

// TODO - remove
#include <iostream>
#include <format>
#include "../IO/io.h"

#include "../Utility/macros.h"
#include "../Utility/unreachable.h"
#include "../Utility/extract.h"

namespace hotia
{

static inline void PowPreReduction(Interval& x, Interval& y)
{
	size_t nums = (x.intNum - 1) + (y.intNum - 1) * 4;

	__m256d shuf1, shuf2;
	switch (nums)
	{
	case 0b1010:
	case 0b1011:
		// Reduce y from 3 -> 2
		y.def[1] = Trinary::AndOr(y.def[1], y.def[2]);
		shuf1 = _mm256_permute4x64_pd(y.infs, 0b00'00'10'00);
		y.infs = _mm256_min_pd(y.infs, shuf1);

		shuf1 = _mm256_permute4x64_pd(y.sups, 0b00'00'10'00);
		y.sups = _mm256_max_pd(y.sups, shuf1);

		y.intNum = 2;
		break;
	case 0b1110:
		// Reduce x from 3 -> 2
		x.def[1] = Trinary::AndOr(x.def[1], x.def[2]);
		shuf1 = _mm256_permute4x64_pd(x.infs, 0b00'00'10'00);
		x.infs = _mm256_min_pd(x.infs, shuf1);

		shuf1 = _mm256_permute4x64_pd(x.sups, 0b00'00'10'00);
		x.sups = _mm256_max_pd(x.sups, shuf1);

		x.intNum = 2;
		break;
	case 0b1111:
		// Reduce y from 4 -> 2
		y.def[0] = Trinary::AndOr(y.def[0], y.def[1]);
		y.def[1] = Trinary::AndOr(y.def[2], y.def[3]);
		shuf1 = _mm256_permute4x64_pd(y.infs, 0b00'00'10'00);
		shuf2 = _mm256_permute4x64_pd(y.infs, 0b00'00'11'01);
		y.infs = _mm256_min_pd(shuf1, shuf2);

		shuf1 = _mm256_permute4x64_pd(y.sups, 0b00'00'10'00);
		shuf2 = _mm256_permute4x64_pd(y.sups, 0b00'00'11'01);
		y.sups = _mm256_max_pd(shuf1, shuf2);

		y.intNum = 2;
		break;
	}
}

Interval pow(const Interval& x, const Interval& y)
{
	HANDLE_EMPTY2(x, y);

	// Pre reduction
	Interval newX = x;
	Interval newY = y;
	PowPreReduction(newX, newY);

	// Output buffers
	double newInfs[16];
	double newSups[16];
	std::array<Trinary, 16> newDef;
	size_t writeIdx = 0;

	for (size_t yi = 0; yi < newY.intNum; yi++)
	{
		for (size_t xi = 0; xi < newX.intNum; xi++)
		{
			double xInf = EXTRACT(newX.infs, xi);
			double xSup = EXTRACT(newX.sups, xi);
			double yInf = EXTRACT(newY.infs, yi);
			double ySup = EXTRACT(newY.sups, yi);

			bool splitting = (ySup <= 0 && yInf < 0 && xInf < 0)
				|| (ySup > 0 && xInf < 0 && xSup < 0)
				|| (yInf < 0 && ySup > 0 && xInf > -1 && xInf < 0)
				|| (xInf > -1 && xInf < 0 && xSup == 0 && yInf <= 0);
		}
	}
}

} // End namespace hotia