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
#include "../Utility/nudge.h"
#include "../Reduction/reduction.h"
#include "../Sleef/hotiasleef.h"

#define BOOL(u8) ((u8) & 1)

namespace hotia
{

enum class ValueType : uint8_t { Constant, Inputs };
enum BufferFlags : uint8_t { NoFlags = 0, ShouldNudge = 1, ForceNegative = 2 };

class OutputBuffer
{
public:
	OutputBuffer()
	{
		memset(flags.data(), 0, sizeof(flags));
	}

	void SetConstant(size_t idx, double val, BufferFlags flags_)
	{
		xs[idx] = val;
		types[idx] = ValueType::Constant;
		hasOptions[idx] = false;
		flags[idx] |= flags_;
	}
	void SetInputs(size_t idx, double x, double y, BufferFlags flags_)
	{
		xs[idx] = x;
		ys[idx] = y;
		types[idx] = ValueType::Inputs;
		hasOptions[idx] = false;
		flags[idx] |= flags_;
		flags[idx] |= ShouldNudge;
}
	void SetConstantOption(size_t idx, bool firstOption, double val, BufferFlags flags_)
	{
		hasOptions[idx] = true;

		if (!firstOption) idx += 16;
		xs[idx] = val;
		types[idx] = ValueType::Constant;
		flags[idx] |= flags_;
	}
	void SetInputsOption(size_t idx, bool firstOption, double x, double y, BufferFlags flags_)
	{
		hasOptions[idx] = true;

		if (!firstOption) idx += 16;
		xs[idx] = x;
		ys[idx] = y;
		types[idx] = ValueType::Inputs;
		flags[idx] |= flags_;
		flags[idx] |= ShouldNudge;
	}

public:
	std::array<double, 32> xs, ys;
	std::array<ValueType, 32> types;
	std::array<uint8_t, 32> flags;
	std::array<bool, 16> hasOptions;
};

void Serialize(std::array<double, 16>& infsOut, std::array<double, 16>& supsOut,
	const OutputBuffer& infs, const OutputBuffer& sups, size_t num)
{
	enum ComputeFlags { UseMin = 4 };

	class ComputeBuffer
	{
	public:
		void Push(double x, double y, double* dest, uint8_t flags_)
		{
			xBuf[writeIdx] = x;
			yBuf[writeIdx] = y;
			dests[writeIdx] = dest;
			flags[writeIdx] = flags_;
			writeIdx++;

			if (writeIdx == 4) Flush();
		}
		void Flush()
		{
			if (writeIdx == 0) return;

			// Compute pows
			__m256d pows = Sleef_powd4_u10avx2(_mm256_loadu_pd(xBuf.data()), _mm256_loadu_pd(yBuf.data()));
			double powsMem[4];
			_mm256_storeu_pd(powsMem, pows);

			// Force negative
			for (size_t i = 0; i < 4; i++)
			{
				if (flags[i] & ForceNegative) powsMem[i] = -std::abs(powsMem[i]);
			}

			// Store back to destinations
			for (size_t i = 0; i < writeIdx; i++)
			{
				if (flags[i] & UseMin)
					*dests[i] = std::min(*dests[i], powsMem[i]);
				else
					*dests[i] = std::max(*dests[i], powsMem[i]);
			}

			// Reset writeIdx
			writeIdx = 0;
		}

	protected:
		std::array<double, 4> xBuf, yBuf;
		std::array<double*, 4> dests;
		std::array<uint8_t, 4> flags;
		size_t writeIdx = 0;
	};

	ComputeBuffer compute;

	static constexpr double Infinity = std::numeric_limits<double>::infinity();

	// Set all infs to inf
	std::fill(infsOut.begin(), infsOut.end(), Infinity);

	// Set all sups to -inf
	std::fill(supsOut.begin(), supsOut.end(), -Infinity);

	// infs buf 1
	for (size_t bufIdx = 0; bufIdx < num; bufIdx++)
	{
		if (infs.types[bufIdx] == ValueType::Inputs)
			compute.Push(infs.xs[bufIdx], infs.ys[bufIdx], &infsOut[bufIdx], UseMin | infs.flags[bufIdx]);
		else
			infsOut[bufIdx] = infs.xs[bufIdx];
	}

	// infs buf 2
	for (size_t bufIdx = 0; bufIdx < num; bufIdx++)
	{
		if (!infs.hasOptions[bufIdx]) continue;

		if (infs.types[bufIdx + 16] == ValueType::Inputs)
			compute.Push(infs.xs[bufIdx + 16], infs.ys[bufIdx + 16], &infsOut[bufIdx], UseMin | infs.flags[bufIdx + 16]);
		else
			infsOut[bufIdx] = std::min(infsOut[bufIdx], infs.xs[bufIdx + 16]);
	}

	// sups buf 1
	for (size_t bufIdx = 0; bufIdx < num; bufIdx++)
	{
		if (sups.types[bufIdx] == ValueType::Inputs)
			compute.Push(sups.xs[bufIdx], sups.ys[bufIdx], &supsOut[bufIdx], ~UseMin & sups.flags[bufIdx]);
		else
			supsOut[bufIdx] = sups.xs[bufIdx];
	}

	// sups buf 2
	for (size_t bufIdx = 0; bufIdx < num; bufIdx++)
	{
		if (!sups.hasOptions[bufIdx]) continue;

		if (sups.types[bufIdx + 16] == ValueType::Inputs)
			compute.Push(sups.xs[bufIdx + 16], sups.ys[bufIdx + 16], &supsOut[bufIdx], ~UseMin & sups.flags[bufIdx + 16]);
		else
			supsOut[bufIdx] = std::max(supsOut[bufIdx], sups.xs[bufIdx + 16]);
	}

	compute.Flush();

	// Nudging
	for (size_t i = 0; i < num; i++)
		if ((infs.flags[i] & ShouldNudge) || (infs.flags[i + 16] & ShouldNudge))
			infsOut[i] = std::nextafter(infsOut[i], -Infinity);

	for (size_t i = 0; i < num; i++)
		if ((sups.flags[i] & ShouldNudge) || (sups.flags[i + 16] & ShouldNudge))
			supsOut[i] = std::nextafter(supsOut[i], Infinity);
}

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
	OutputBuffer newInfs, newSups;
	std::array<Trinary, 16> newDef;
	bool newAllDef = x.allDef && y.allDef;
	bool newAllCont = x.allCont && y.allCont;
	size_t writeIdx = 0;

	for (size_t yIdx = 0; yIdx < newY.intNum; yIdx++)
	{
		for (size_t xIdx = 0; xIdx < newX.intNum; xIdx++)
		{
			double xInf = EXTRACT(newX.infs, xIdx);
			double xSup = EXTRACT(newX.sups, xIdx);
			double yInf = EXTRACT(newY.infs, yIdx);
			double ySup = EXTRACT(newY.sups, yIdx);

			double yInfRound = std::ceil(yInf);
			double ySupRound = std::floor(ySup);

			// === Property Tracking ===
			bool yPointInt = (yInf == ySup) && (yInf == yInfRound);
			bool yNoInt = ySupRound < yInfRound;

			Trinary def = x.def[xIdx] && y.def[yIdx];
			if (xInf == 0 && xSup == 0 && ySup <= 0) def = F; // 0^negative
			if (yNoInt && xSup < 0) def = F; // negative^no-int
			if (yNoInt && xSup == 0 && ySup <= 0) def = F; // [i,0]^negative no-int

			if (xInf <= 0 && xSup >= 0 && yInf <= 0 && ySup >= 0) def.ClearInf(); // Contains 0^0
			if (xInf < 0 && !yPointInt) def.ClearInf(); // [negative,s]^not-point-int
			if (xInf <= 0 && ySup >= 0 && yInf <= 0) def.ClearInf(); // Contains 0^negative

			newAllDef &= def.Inf();

			if (def == F) continue;

			newDef[writeIdx] = def;
			// =========================
			
			// Intervals with negative x but no integers in y
			if (yNoInt) xInf = std::max(xInf, 0.0);

			if (xInf >= 0) // Fully non-negative x
			{
				// === Boolean Table ===
				uint8_t xiez = (xInf == 0);
				uint8_t xsez = (xSup == 0);

				uint8_t xilo = (xInf < 1);
				uint8_t xigo = (xInf > 1);

				uint8_t xslo = (xSup < 1);
				uint8_t xsgo = (xSup > 1);

				uint8_t yilz = (yInf < 0);
				uint8_t yigz = (yInf > 0);

				uint8_t yslz = (ySup < 0);
				uint8_t ysgz = (ySup > 0);
				// =====================

				// Has Options
				uint8_t hasOptions = xilo & xsgo & yilz & ysgz;
				if (BOOL(hasOptions))
				{
					newInfs.SetInputsOption(writeIdx, true, xInf, ySup, NoFlags);
					newInfs.SetInputsOption(writeIdx, false, xSup, yInf, NoFlags);
					newSups.SetInputsOption(writeIdx, true, xInf, yInf, NoFlags);
					newSups.SetInputsOption(writeIdx, false, xSup, ySup, NoFlags);

					writeIdx++;
					continue;
				}

				// === Inf ===
				uint8_t infIsConst = xsgo & yilz & (~ysgz | ~xilo) | ~xiez & xilo & ysgz | xslo & yslz | xigo & yigz;
				infIsConst = ~infIsConst;
				if (BOOL(infIsConst))
				{
					uint8_t isZ = xilo & ysgz;
					double inf = (BOOL(isZ)) ? 0 : 1;
					newInfs.SetConstant(writeIdx, inf, NoFlags);
				}
				else
				{
					uint8_t xIsI = ~yilz | xilo & ysgz;
					double inputX = (BOOL(xIsI)) ? xInf : xSup;

					uint8_t yIsI = ~xilo | xsgo & yilz;
					double inputY = (BOOL(yIsI)) ? yInf : ySup;

					newInfs.SetInputs(writeIdx, inputX, inputY, NoFlags);
				}

				// === Sup ===
				uint8_t supIsConst = xsgo & ysgz & (~yilz | ~xilo) | ~xsez & xslo & yigz |
					~xiez & xilo & yilz | yslz & (xilo & ~xslo & ~xsgo | xigo);
				supIsConst = ~supIsConst;
				if (BOOL(supIsConst))
				{
					double sup;
					uint8_t isZ = xsez;
					uint8_t isI = xilo & yilz ;

					if (BOOL(isZ)) sup = 0;
					else if (BOOL(isI)) sup = Infinity;
					else sup = 1;

					newSups.SetConstant(writeIdx, sup, NoFlags);
				}
				else
				{
					uint8_t xIsI = ~ysgz | xilo & yilz;
					double inputX = (BOOL(xIsI)) ? xInf : xSup;

					uint8_t yIsI = ~xsgo | xilo & yilz;
					double inputY = (BOOL(yIsI)) ? yInf : ySup;
						
					newSups.SetInputs(writeIdx, inputX, inputY, NoFlags);
				}

				writeIdx++;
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

				// === Part 1 Inf ===
				uint8_t part1InfConst = ~po & (~xslm & ~xsgm & ~ne | ~xslz & ~yilz)
					| ~xilm & (~xslo & ~xsgo & ~po | ~ne & (~xigm & po | ~yigz & ysgz) | ~xsgm)
					| ~pe & (~xslm & ~xsgm & no | ~yslz & (~xsgo & ~ne & ~po | ~xsgm & ~yigz) | ~no & (~xilm & ~xigm & ~xsgo | ~yigz & ysgz))
					| ~xslz & no;

				if (BOOL(part1InfConst)) // Part 1 inf is a constant value (no options and no pow)
				{
					double part1Inf;
					BufferFlags flags = NoFlags;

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
					if (BOOL(isXSM1))
					{
						part1Inf = 1.0 / xSup;
						flags = ShouldNudge;
					}

					// Add to buffer
					newInfs.SetConstant(writeIdx, part1Inf, flags);
				}
				else
				{
					uint8_t hasOptions = xigm & xsgz & ~xsgo & ~po | xilm & (xsgm & no & po | xsgo & ne);
					if (BOOL(hasOptions))
					{
						// == Option 1 ==
						uint8_t option1IsXI = ~xigm & ~xsgo & ~pe;
						if (yInfRound == ySupRound)
							newInfs.SetInputsOption(writeIdx, true, xInf, yInfRound, BOOL(yInfIsEven) ? NoFlags : ForceNegative);
						else if (BOOL(option1IsXI))
							newInfs.SetConstantOption(writeIdx, true, xInf, NoFlags);
						else
							newInfs.SetInputsOption(writeIdx, true, xInf, ySupOdd, ForceNegative);

						// == Option 2 ==
						// siO
						uint8_t option2IsSIO = ~xigm & ~xsgo & ne;
						uint8_t option2IsXSM1 = ~ne;
						uint8_t option2IsSIT = ~xigm & ~po;

						if (BOOL(option2IsSIO))
							newInfs.SetInputsOption(writeIdx, false, xSup, yInfOdd, ForceNegative);
						else if (BOOL(option2IsXSM1))
							newInfs.SetConstantOption(writeIdx, false, 1.0 / xSup, ShouldNudge);
						else if (BOOL(option2IsSIT))
							newInfs.SetInputsOption(writeIdx, false, xSup, yInf, NoFlags);
						else
							newInfs.SetInputsOption(writeIdx, false, xSup, ySup, NoFlags);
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
						BufferFlags flags = ForceNegative;

						uint8_t inputYIsIT = xsgo & ~yigz & ~pe;
						uint8_t inputYIsIO = ~xilm & po & pe | xsgm & ne & no;
						if (BOOL(inputYIsIT)) // True yInf
						{
							inputY = yInf;
							flags = NoFlags;
						}
						else
						{
							if (yInfRound == ySupRound) // y_
							{
								inputY = yInfRound;
								flags = BOOL(yInfIsEven) ? NoFlags : ForceNegative;
							}
							else if (BOOL(inputYIsIO)) // Odd yInf
								inputY = yInfOdd;
							else // Odd ySup
								inputY = ySupOdd;
						}

						// Add to buffer
						newInfs.SetInputs(writeIdx, inputX, inputY, flags);
					}
				}

				// === Part 1 Sup ===
				uint8_t part1SupConst = xsgm & xslz & po & pe | xigm & yslz & no | xsgo & ~yilz & ysgz
					| ne & (xsgm & xslz & ~no | xslm) | yigz & (xsgm & xslz & po | xslo & (xsgz & ~pe | xigm & pe) | xslm)
					| xilm & (pe & (xsgm & (~xsgz & ~ne | ~yilz) | ~po) | no & (xsgm & xslz & po | ne & (~po | xslz) | yslz));
				part1SupConst = ~part1SupConst;

				if (BOOL(part1SupConst)) // Part 1 sup is a constant value (no options and no pow)
				{
					double part1Sup;
					BufferFlags flags = NoFlags;

					uint8_t isZ = ~xslz & ~xsgz & ~pe & (~xigm & po | ysgz & ~no);
					uint8_t isI = ~xigm & po & (xsgz & no | ~xslz & ne) | ~no & (~xslz & ne | xsgz & yilz);
					uint8_t isXI2 = xigm & ~xslz & ~xsgz & ~no & po;
					uint8_t isXSM1 = xigm & xslz & ne & ~po | xslm & no & pe;
					uint8_t isXIM1 = no & (xigm & (~ne | ~xslz) | xilm);
					uint8_t isXS = po & (xsgm & ~xsgz & ~pe | xslm);
					uint8_t isO = xilm & yigz & ~pe | ~no & ~po | ~xslz & po;

					if (BOOL(isZ)) part1Sup = 0;
					else if (BOOL(isI)) part1Sup = Infinity;
					else if (BOOL(isXI2)) { part1Sup = xInf * xInf; flags = ShouldNudge; }
					else if (BOOL(isXSM1)) { part1Sup = 1.0 / xSup; flags = ShouldNudge; }
					else if (BOOL(isXIM1)) { part1Sup = 1.0 / xInf; flags = ShouldNudge; }
					else if (BOOL(isXS)) part1Sup = xSup;
					else if (BOOL(isO)) part1Sup = 1;
					else part1Sup = -1;

					// Add to buffer
					newSups.SetConstant(writeIdx, part1Sup, flags);
				}
				else
				{
					uint8_t hasOptions = xilm & xsgm & xslz & no & po | pe & (xigm & xsgz & ~xsgo | xilm & xsgo);
					if (BOOL(hasOptions))
					{
						// == Option 1 ==
						uint8_t option1iio = ne;
						uint8_t option1xim1 = ~xsgo & ~yigz & ~ne;
						uint8_t option1ise = ~xigm & ~no & po;
						uint8_t option1iie = ~xsgo & ~no & po;
						uint8_t option1i_ = (yInfRound == ySupRound);

						if (BOOL(option1iio)) newSups.SetInputsOption(writeIdx, true, xInf, yInfOdd, ForceNegative);
						if (BOOL(option1xim1)) newSups.SetConstantOption(writeIdx, true, 1.0 / xInf, ShouldNudge);
						if (BOOL(option1ise)) newSups.SetInputsOption(writeIdx, true, xInf, ySupEven, NoFlags);
						if (BOOL(option1iie)) newSups.SetInputsOption(writeIdx, true, xInf, yInfEven, NoFlags);
						if (BOOL(option1i_)) newSups.SetInputsOption(writeIdx, true, xInf, yInfRound, BOOL(yInfIsEven) ? NoFlags : ForceNegative);

						// == Option 2 ==
						uint8_t option2xs = ~pe;
						uint8_t option2sso = ~xsgo & ~yigz & pe;
						uint8_t option2sst = ~xigm & ~no;
						uint8_t option2sit = ~xsgo & ~no;

						if (BOOL(option2xs)) newSups.SetConstantOption(writeIdx, false, xSup, NoFlags);
						if (BOOL(option2sso)) newSups.SetInputsOption(writeIdx, false, xSup, ySupOdd, ForceNegative);
						if (BOOL(option2sst)) newSups.SetInputsOption(writeIdx, false, xSup, ySup, NoFlags);
						if (BOOL(option2sit)) newSups.SetInputsOption(writeIdx, false, xSup, yInf, NoFlags);

					}
					else // Value is equal to the pow of two inputs
					{
						// == X input ==
						double inputX;
						uint8_t inputXIsS = ~xilm & xslz & po | ~no & (xslz & po | ~xilm & xsgo | ~pe);
						if (BOOL(inputXIsS)) inputX = xSup;
						else inputX = xInf;

						// == Y input ==
						double inputY;
						BufferFlags flags = NoFlags;

						if (yInfRound == ySupRound)
							inputY = yInfRound;
						else
						{
							uint8_t inputYiO = xilm & ne | ~xsgm;
							uint8_t inputYiE = xigm & ~xslz & ~xsgo & pe;
							uint8_t inputYiT = xsgz & ~xsgo & po & ~pe;
							uint8_t inputYsO = xsgm & xslz & pe | ~xilm & yilz;
							uint8_t inputYsE = ~xigm & ~xslz & ~xsgo & pe;
							uint8_t inputYsT = xsgo & ~no;

							if (BOOL(inputYiO)) { inputY = yInfOdd; flags = ForceNegative; }
							if (BOOL(inputYiE)) inputY = yInfEven;
							if (BOOL(inputYiT)) inputY = yInf;
							if (BOOL(inputYsO)) { inputY = ySupOdd; flags = ForceNegative; }
							if (BOOL(inputYsE)) inputY = ySupEven;
							if (BOOL(inputYsT)) inputY = ySup;
						}

						// Add to buffer
						newSups.SetInputs(writeIdx, inputX, inputY, flags);
					}
				}

				writeIdx++;

				// Skip non-splitting intervals
				uint8_t splitting = xslz & po & pe | no & (xsgz & ~po | xigm & ~yslz) | ~xsgz &
					(xigm & ~xslz & ~yigz & ysgz | ~pe & (~yigz & (~xslz & ysgz | po) | no & (ne | ~yslz)));
				if (BOOL(~splitting)) continue;

				// Add def for second part
				newDef[writeIdx] = def;

				// === Part 2 Inf ===
				uint8_t part2InfConst = xslo & yslz & (~ne | xigm) | xilm & ne & (po | ~ysgz | xslz)
					| xsgm & xslz & pe | xsgo & ~ysgz | xslm & yigz;
				part2InfConst = ~part2InfConst;

				if (BOOL(part2InfConst))
				{
					double part2Inf;

					uint8_t isZ = ~xslz & ysgz & no & ~po;
					uint8_t isXI = xigm & no & po & (~ne | ~xslz);

					if (BOOL(isZ)) part2Inf = 0;
					else if (BOOL(isXI)) part2Inf = xInf;
					else part2Inf = 1;

					newInfs.SetConstant(writeIdx, part2Inf, NoFlags);
				}
				else
				{
					uint8_t hasOptions = ne & (xigm & xsgz & ~xsgo | xilm & (xsgm & pe | xsgo));

					if (BOOL(hasOptions))
					{
						// == Option 1 ==
						uint8_t option1iiE = ~xigm;
						if (BOOL(option1iiE)) newInfs.SetInputsOption(writeIdx, true, xInf, yInfEven, NoFlags);
						else newInfs.SetInputsOption(writeIdx, true, xInf, ySupEven, NoFlags);

						// == Option 2 ==
						uint8_t option2siT = ~xigm & ~pe;
						uint8_t option2ssT = ~xsgo & ~pe;
						uint8_t option2ssE = ~xsgo & ~yslz;

						if (BOOL(option2siT)) newInfs.SetInputsOption(writeIdx, false, xSup, yInf, NoFlags);
						else if (BOOL(option2ssT)) newInfs.SetInputsOption(writeIdx, false, xSup, ySup, NoFlags);
						else if (BOOL(option2ssE)) newInfs.SetInputsOption(writeIdx, false, xSup, ySupEven, NoFlags);
					}
					else
					{
						// X input
						uint8_t xIsI = ne & (~xsgo & ~pe | xilm);
						double part2InfX = (BOOL(xIsI)) ? xInf : xSup;

						// Y input
						double part2InfY;
						uint8_t yIsiE = xilm & ne | ~xsgm;
						uint8_t yIsiT = xsgo;
						uint8_t yIssE = xsgm & pe | ~xilm & ~xsgz;
						uint8_t yIssT = ~xsgo & ~ne & ~pe;

						if (BOOL(yIsiE)) part2InfY = yInfEven;
						else if (BOOL(yIsiT)) part2InfY = yInf;
						else if (BOOL(yIssE)) part2InfY = ySupEven;
						else if (BOOL(yIssT)) part2InfY = ySup;

						newInfs.SetInputs(writeIdx, part2InfX, part2InfY, NoFlags);
					}
				}

				// === Part 2 Sup ===
				uint8_t part2SupConst = xsgm & xslz & ne | xilm & pe | xslm & yslz | xigm & yigz;
				part2SupConst = ~part2SupConst;

				if (BOOL(part2SupConst))
				{
					uint8_t isI = xsgz | ~xslz & ne;
					double part2Sup = (BOOL(isI)) ? Infinity : 1;
					newSups.SetConstant(writeIdx, part2Sup, NoFlags);
				}
				else
				{
					uint8_t hasOptions = xilm & xsgm & ne & pe;
					if (BOOL(hasOptions))
					{
						newSups.SetInputsOption(writeIdx, true, xInf, ySupEven, NoFlags);
						newSups.SetInputsOption(writeIdx, false, xSup, yInfEven, NoFlags);
					}
					else
					{
						uint8_t isI = xilm & pe | ~ne;
						double inputX = (BOOL(isI)) ? xInf : xSup;

						uint8_t isIE = ~xilm | xsgm & ne;
						double inputY = (BOOL(isIE)) ? yInfEven : ySupEven;

						newSups.SetInputs(writeIdx, inputX, inputY, NoFlags);
					}
				}

				writeIdx++;
			}
		}
	}

	if (writeIdx == 0) return Interval::Empty();

	// Update cont
	if (writeIdx > 1) newAllCont = false;

	// Serialize buffers
	std::array<double, 16> newInfsMem, newSupsMem;
	Serialize(newInfsMem, newSupsMem, newInfs, newSups, writeIdx);

	// Load to packs
	__m256d infsPacks[4], supsPacks[4];
	for (size_t i = 0; i < 4; i++)
	{
		infsPacks[i] = _mm256_loadu_pd(newInfsMem.data() + i * 4);
		supsPacks[i] = _mm256_loadu_pd(newSupsMem.data() + i * 4);
	}

	return Reduce(infsPacks, supsPacks, newDef.data(), newAllDef, newAllCont, writeIdx);
}

} // End namespace hotia