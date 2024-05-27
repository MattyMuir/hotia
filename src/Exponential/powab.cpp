#pragma clang diagnostic ignored "-Wbitwise-op-parentheses"
#include "powab.h"

#include <limits>

// TODO - remove
#include <iostream>
#include <format>
#include "../IO/io.h"

#include "../Utility/macros.h"
#include "../Utility/unreachable.h"
#include "../Utility/extract.h"

#define BOOL(u8) (u8 & 1)

namespace hotia
{

void PowPreReduction(Interval& x, Interval& y)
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

	// Constants
	static constexpr double Infinity = std::numeric_limits<double>::infinity();

	// Pre reduction
	Interval newX = x;
	Interval newY = y;
	PowPreReduction(newX, newY);

	// Output buffers
	double newInfs[16];
	double newSups[16];
	std::array<Trinary, 16> newDef;
	size_t writeIdx = 0;

	for (size_t yIdx = 0; yIdx < newY.intNum; yIdx++)
	{
		for (size_t xIdx = 0; xIdx < newX.intNum; xIdx++)
		{
			double xInf = EXTRACT(newX.infs, xIdx);
			double xSup = EXTRACT(newX.sups, xIdx);
			double yInf = EXTRACT(newY.infs, yIdx);
			double ySup = EXTRACT(newY.sups, yIdx);

			if (xInf >= 0) // Fully non-negative x
			{
				
			}
			else // Partially negative x
			{
				// === Boolean Table ===
				uint8_t xilm = (xInf < -1);
				uint8_t xigm = (xInf > -1);

				uint8_t xslm = (xSup < -1);
				uint8_t xsgm = (xSup > -1);
				uint8_t xslz = (xSup < 0);
				uint8_t xsgz = (xSup > 0);
				uint8_t xslo = (xSup < 1);
				uint8_t xsgo = (xSup > 1);

				uint8_t yilz = (yInf < 0);
				uint8_t yigz = (yInf > 0);

				uint8_t yslz = (ySup < 0);
				uint8_t ysgz = (ySup > 0);

				int64_t yInfRound = std::ceil(yInf);
				int64_t ySupRound = std::floor(ySup);

				uint8_t ne = (yInfRound <= -2) & (yInfRound % 2 == 0 | ySupRound > yInfRound);
				uint8_t no = (yInfRound <= -1) & (yInfRound % 2 == -1 | ySupRound > yInfRound);
				uint8_t po = (ySupRound >= 1) & (yInfRound % 2 == 1 | ySupRound > yInfRound);
				uint8_t pe = (ySupRound >= 2) & (yInfRound % 2 == 0 | ySupRound > yInfRound);
				// =====================

				// Determine splitting intervals
				uint8_t splitting = xslz & po & pe | no & (xsgz & ~po | xigm & ~yslz) | ~xsgz &
					(xigm & ~xslz & ~yigz & ysgz | ~pe & (~yigz & (~xslz & ysgz | po) | no & (ne | ~yslz)));

				// === Part 1 Inf ===
				double part1Inf;

				// -inf
				uint8_t part1InfNI = ~xslz & no;
				if (BOOL(part1InfNI)) part1Inf = -Infinity;

				// -1
				uint8_t part1InfNO = ~xslm & ~xsgm & no & ~po | ~xilm & po & (~xigm & ~no | ~xsgm);
				if (BOOL(part1InfNO)) part1Inf = -1;

				// 0
				uint8_t part1InfZ = ~xslz & ysgz & ~no & ~po;
				if (BOOL(part1InfZ)) part1Inf = 0;

				// 1
				uint8_t part1InfPO = ~no & (~xilm & ~xsgo & ~ysgz & (~xslo | ~xigm) |
					~ne & (~po & (xslz & ~pe | ~xslm & ~xsgm) | ~xsgo & ~ysgz)) | ~yilz & ~ysgz;
				if (BOOL(part1InfPO)) part1Inf = 1;
			}
		}
	}

	return Interval::Empty();
}

} // End namespace hotia