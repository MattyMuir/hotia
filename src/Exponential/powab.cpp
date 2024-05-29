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

class OutputBuffer
{
protected:
	enum class ValueType : uint8_t {
		Constant, Inputs
	};

public:
	void SetConstant(size_t idx, double val)
	{
		xs0[idx] = val;
		types0[idx] = ValueType::Constant;
		options[idx] = false;
	}

	void SetInputs(size_t idx, double x, double y)
	{
		xs0[idx] = x;
		ys0[idx] = y;
		types0[idx] = ValueType::Inputs;
		options[idx] = false;
	}

	void SetConstantOption(size_t idx, bool firstOption, double val)
	{
		if (firstOption)
		{
			xs0[idx] = val;
			types0[idx] = ValueType::Constant;
		}
		else
		{
			xs1[idx] = val;
			types1[idx] = ValueType::Constant;
		}
		options[idx] = true;
	}

	void SetInputsOption(size_t idx, bool firstOption, double x, double y)
	{
		if (firstOption)
		{
			xs0[idx] = x;
			ys0[idx] = y;
			types0[idx] = ValueType::Inputs;
		}
		else
		{
			xs1[idx] = x;
			ys1[idx] = y;
			types1[idx] = ValueType::Inputs;
		}
		options[idx] = true;
	}

	double operator[](size_t idx) const
	{
		// Options
		if (options[idx])
		{
			double z1;
			if (types0[idx] == ValueType::Constant)
				z1 = xs0[idx];
			else
				z1 = std::pow(xs0[idx], ys0[idx]);

			double z2;
			if (types1[idx] == ValueType::Constant)
				z2 = xs1[idx];
			else
				z2 = std::pow(xs1[idx], ys1[idx]);

			return std::min(z1, z2);
		}

		// No options
		if (types0[idx] == ValueType::Constant)
			return xs0[idx];

		return std::pow(xs0[idx], ys0[idx]);
	}

protected:
	std::array<double, 16> xs0, ys0, xs1, ys1;
	std::array<ValueType, 16> types0, types1;
	std::array<bool, 16> options;
};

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
	OutputBuffer newInfs;
	OutputBuffer newSups;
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

				double yInfRound = std::ceil(yInf);
				double ySupRound = std::floor(ySup);
				uint8_t yInfIsEven = (std::fmod(yInfRound, 2) == 0);
				uint8_t ySupIsEven = (std::fmod(ySupRound, 2) == 0);

				uint8_t ne = (yInfRound <= -2) & (yInfIsEven | (ySupRound > yInfRound));
				uint8_t no = (yInfRound <= -1) & (~yInfIsEven | (ySupRound > yInfRound));
				uint8_t po = (ySupRound >= 1) & (~yInfIsEven | (ySupRound > yInfRound));
				uint8_t pe = (ySupRound >= 2) & (yInfIsEven | (ySupRound > yInfRound));
				// =====================

				// Corner Constants
				double yInfOdd = yInfRound + (yInfIsEven ? 1.0 : 0.0);
				double yInfEven = yInfRound + (yInfIsEven ? 0.0 : 1.0);
				double ySupOdd = ySupRound - (ySupIsEven ? 1.0 : 0.0);
				double ySupEven = ySupRound - (ySupIsEven ? 0.0 : 1.0);

				// Determine splitting intervals
				uint8_t splitting = xslz & po & pe | no & (xsgz & ~po | xigm & ~yslz) | ~xsgz &
					(xigm & ~xslz & ~yigz & ysgz | ~pe & (~yigz & (~xslz & ysgz | po) | no & (ne | ~yslz)));

				// === Part 1 Inf ===
				uint8_t part1InfConst = ~po & (~xslm & ~xsgm & ~ne | ~xslz & ~yilz)
					| ~xilm & (~xslo & ~xsgo & ~po | ~ne & (~xigm & po | ~yigz & ysgz) | ~xsgm)
					| ~pe & (~xslm & ~xsgm & no | ~yslz & (~xsgo & ~ne & ~po | ~xsgm & ~yigz) | ~no & (~xilm & ~xigm & ~xsgo | ~yigz & ysgz))
					| ~xslz & no;

				if (BOOL(part1InfConst)) // Part 1 inf is a constant value (no options and no pow)
				{
					double part1Inf;

					// -inf
					uint8_t isNI = ~xslz & no;
					if (BOOL(isNI)) part1Inf = -Infinity;
					
					// -1
					uint8_t isNO = ~xslm & ~xsgm & no & ~po | ~xilm & po & (~xigm & ~no | ~xsgm);
					if (BOOL(isNO)) part1Inf = -1;

					// 0
					uint8_t isZ = ~xslz & ysgz & ~no & ~po;
					if (BOOL(isZ)) part1Inf = 0;

					// 1
					uint8_t isPO = ~no & (xslz & ~po | ~ysgz);
					if (BOOL(isPO)) part1Inf = 1;

					// xi
					uint8_t isXI = po & (~no & (xigm | xilm) | xilm & xslz);
					if (BOOL(isXI)) part1Inf = xInf;

					// xs^-1
					uint8_t isXSM1 = no & (xslm & ~po | xsgm & xslz);
					if (BOOL(isXSM1)) part1Inf = 1.0 / xSup;

					// Add to buffer
					newInfs.SetConstant(writeIdx, part1Inf);
				}
				else
				{
					uint8_t hasOptions = xigm & xsgz & ~xsgo & ~po | xilm & (xsgm & no & po | xsgo & ne);
					if (BOOL(hasOptions))
					{
						// == Option 1 ==
						uint8_t option1IsXI = ~xigm & ~xsgo & ~pe;
						if (yInfRound == ySupRound)
							newInfs.SetInputsOption(writeIdx, true, xInf, yInfRound);
						else if (BOOL(option1IsXI))
							newInfs.SetConstantOption(writeIdx, true, xInf);
						else
							newInfs.SetInputsOption(writeIdx, true, xInf, ySupOdd);

						// == Option 2 ==
						// siO
						uint8_t option2IsSIO = ~xigm & ~xsgo & ne;
						if (BOOL(option2IsSIO))
							newInfs.SetInputsOption(writeIdx, false, xSup, yInfOdd);

						// xs^-1
						uint8_t option2IsXSM1 = ~ne;
						if (BOOL(option2IsXSM1))
							newInfs.SetConstantOption(writeIdx, false, 1.0 / xSup);

						uint8_t option2IsSIT = ~xigm & ~po;
						if (BOOL(option2IsSIT)) // siT
							newInfs.SetInputsOption(writeIdx, false, xSup, yInf);
						else // ssT
							newInfs.SetInputsOption(writeIdx, false, xSup, ySup);

					}
					else // Value is equal to the pow of two inputs
					{
						// == X input ==
						double inputX;

						uint8_t inputXIsI = ~xsgo & ~no & ~pe | po & (~ne | xilm);
						if (BOOL(inputXIsI)) inputX = xInf;
						else inputX = xSup;

						// == Y input ==
						double inputY;

						uint8_t inputYIsIT = xsgo & ~yigz & ~pe;
						uint8_t inputYIsIO = ~xilm & po & pe | xsgm & ne & no;
						if (BOOL(inputYIsIT)) // True yInf
							inputY = yInf;
						else
						{
							if (yInfRound == ySupRound) // y_
								inputY = yInfRound;
							else if (BOOL(inputYIsIO)) // Odd yInf
								inputY = yInfOdd;
							else // Odd ySup
								inputY = ySupOdd;
						}

						// Add to buffer
						newInfs.SetInputs(writeIdx, inputX, inputY);
					}
				}

				writeIdx++;
			}
		}
	}

	return Interval::Empty();
}

} // End namespace hotia