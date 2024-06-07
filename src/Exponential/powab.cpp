#pragma clang diagnostic ignored "-Wbitwise-op-parentheses"
// NOLINTBEGIN(readability-function-cognitive-complexity)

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

enum class ValueType : uint8_t { Constant = 0, Inputs };

class OutputBuffer
{
public:
	void SetConstant(size_t idx, double val)
	{
		xs[idx] = val;
	}
	void SetInputs(size_t idx, double x, double y, bool forceNegative_)
	{
		xs[idx] = x;
		ys[idx] = y;
		types[idx] = ValueType::Inputs;
		forceNegative[idx] = forceNegative_;
	}
	void SetConstantOption(size_t idx, bool firstOption, double val)
	{
		hasOptions[idx] = true;

		if (!firstOption) idx += 16;
		xs[idx] = val;
	}
	void SetInputsOption(size_t idx, bool firstOption, double x, double y, bool forceNegative_)
	{
		hasOptions[idx] = true;

		if (!firstOption) idx += 16;
		xs[idx] = x;
		ys[idx] = y;
		types[idx] = ValueType::Inputs;
		forceNegative[idx] = forceNegative_;
	}

public:
	std::array<double, 32> xs, ys;
	std::array<ValueType, 32> types{};
	std::array<bool, 32> forceNegative{};
	std::array<bool, 16> hasOptions{};
};

static inline __m256d BoolsToMask(std::array<bool, 4> arr)
{
	uint32_t arrPunn = std::bit_cast<uint32_t>(arr);
	arrPunn <<= 7;
	__m128i boolPack = _mm_cvtsi32_si128(arrPunn);
	__m256i boolPackExt = _mm256_cvtepi8_epi64(boolPack);
	return _mm256_castsi256_pd(boolPackExt);
}

class ComputeBuffer
{
public:
	void Push(double x, double y, double* dest, bool useMin_, bool forceNegative_)
	{
		xBuf[writeIdx] = x;
		yBuf[writeIdx] = y;
		dests[writeIdx] = dest;
		useMin[writeIdx] = useMin_;
		forceNegative[writeIdx] = forceNegative_;
		writeIdx++;

		if (writeIdx == 4) Flush();
	}
	void Flush()
	{
		if (writeIdx == 0) return;

		// Compute pows
		__m256d xBufP = _mm256_loadu_pd(xBuf.data());
		__m256d yBufP = _mm256_loadu_pd(yBuf.data());
		__m256d pows = Sleef_powd4_u10avx2(xBufP, yBufP);

		// Force negative
		__m256d forceNegMask = BoolsToMask(forceNegative);
		__m256d negPows = _mm256_sub_pd(_mm256_setzero_pd(), Abs(pows));
		pows = _mm256_blendv_pd(pows, negPows, forceNegMask);

		// Use 1 / x for pow(x, -1)
		__m256d one = _mm256_set1_pd(1.0);
		__m256d negOne = _mm256_set1_pd(-1.0);
		__m256d expIsNegOne = _mm256_cmp_pd(yBufP, negOne, EQUAL);
		__m256d xRecip = _mm256_div_pd(one, xBufP);
		pows = _mm256_blendv_pd(pows, xRecip, expIsNegOne);

		// Find PZ mask
		__m256d useMinMask = BoolsToMask(useMin);
		__m256d powIsZero = _mm256_cmp_pd(pows, _mm256_setzero_pd(), EQUAL);
		__m256d pzMask = _mm256_xor_pd(useMinMask, forceNegMask);
		pzMask = _mm256_and_pd(pzMask, powIsZero);

		// Nudging
		__m256d nudgedPrev = _mm256_setzero_pd();
		__m256d nudgedNext = _mm256_setzero_pd();
		if (SIZED_ANY(useMinMask, writeIdx)) nudgedPrev = Prev(pows);
		if (SIZED_ANY(NOT(useMinMask), writeIdx)) nudgedNext = Next(pows);

		pows = _mm256_blendv_pd(nudgedNext, nudgedPrev, useMinMask);
		pows = _mm256_blendv_pd(pows, _mm256_setzero_pd(), pzMask);

		// Don't nudge x^1
		__m256d expIsOne = _mm256_cmp_pd(yBufP, one, EQUAL);
		pows = _mm256_blendv_pd(pows, xBufP, expIsOne);

		// Store pows to memory
		STORE(pows);

		// Store back to destinations
		for (size_t i = 0; i < writeIdx; i++)
		{
			if (useMin[i])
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
	std::array<bool, 4> useMin, forceNegative;
	size_t writeIdx = 0;
};

void Serialize(std::array<double, 16>& infsOut, std::array<double, 16>& supsOut,
	const OutputBuffer& infs, const OutputBuffer& sups, size_t num)
{
	// Set all infs / sups to inf / -inf
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	std::fill(infsOut.begin(), infsOut.end(), Infinity);
	std::fill(supsOut.begin(), supsOut.end(), -Infinity);

	ComputeBuffer compute;

	// infs buf 1
	for (size_t bufIdx = 0; bufIdx < num; bufIdx++)
	{
		if (infs.types[bufIdx] == ValueType::Inputs)
			compute.Push(infs.xs[bufIdx], infs.ys[bufIdx], &infsOut[bufIdx], true, infs.forceNegative[bufIdx]);
		else
			infsOut[bufIdx] = infs.xs[bufIdx];
	}

	// infs buf 2
	for (size_t bufIdx = 0; bufIdx < num; bufIdx++)
	{
		if (!infs.hasOptions[bufIdx]) continue;

		if (infs.types[bufIdx + 16] == ValueType::Inputs)
			compute.Push(infs.xs[bufIdx + 16], infs.ys[bufIdx + 16], &infsOut[bufIdx], true, infs.forceNegative[bufIdx + 16]);
		else
			infsOut[bufIdx] = std::min(infsOut[bufIdx], infs.xs[bufIdx + 16]);
	}

	// sups buf 1
	for (size_t bufIdx = 0; bufIdx < num; bufIdx++)
	{
		if (sups.types[bufIdx] == ValueType::Inputs)
			compute.Push(sups.xs[bufIdx], sups.ys[bufIdx], &supsOut[bufIdx], false, sups.forceNegative[bufIdx]);
		else
			supsOut[bufIdx] = sups.xs[bufIdx];
	}

	// sups buf 2
	for (size_t bufIdx = 0; bufIdx < num; bufIdx++)
	{
		if (!sups.hasOptions[bufIdx]) continue;

		if (sups.types[bufIdx + 16] == ValueType::Inputs)
			compute.Push(sups.xs[bufIdx + 16], sups.ys[bufIdx + 16], &supsOut[bufIdx], false, sups.forceNegative[bufIdx + 16]);
		else
			supsOut[bufIdx] = std::max(supsOut[bufIdx], sups.xs[bufIdx + 16]);
	}

	compute.Flush();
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

static inline bool IsEven(double x)
{
	double halved = x * 0.5;
	double truncated = std::trunc(halved);
	return (truncated == halved);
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
			if (xInf <= 0 && xSup >= 0 && yInf <= 0) def.ClearInf(); // Contains 0^negative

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
				uint8_t hasOptions = ~xiez & xilo & xsgo & yilz & ysgz;
				if (BOOL(hasOptions))
				{
					newInfs.SetInputsOption(writeIdx, true, xInf, ySup, false);
					newInfs.SetInputsOption(writeIdx, false, xSup, yInf, false);
					newSups.SetInputsOption(writeIdx, true, xInf, yInf, false);
					newSups.SetInputsOption(writeIdx, false, xSup, ySup, false);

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
					newInfs.SetConstant(writeIdx, inf);
				}
				else
				{
					uint8_t xIsI = ~yilz | xilo & ysgz;
					double inputX = (BOOL(xIsI)) ? xInf : xSup;

					uint8_t yIsI = ~xilo | xsgo & yilz;
					double inputY = (BOOL(yIsI)) ? yInf : ySup;

					newInfs.SetInputs(writeIdx, inputX, inputY, false);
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

					newSups.SetConstant(writeIdx, sup);
				}
				else
				{
					uint8_t xIsI = ~ysgz | xilo & yilz;
					double inputX = (BOOL(xIsI)) ? xInf : xSup;

					uint8_t yIsI = ~xsgo | xilo & yilz;
					double inputY = (BOOL(yIsI)) ? yInf : ySup;
						
					newSups.SetInputs(writeIdx, inputX, inputY, false);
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

				uint8_t yInfIsEven = IsEven(yInfRound);
				uint8_t ySupIsEven = IsEven(ySupRound);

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

				// ^-1 and ^2 constants
				__m256d constantsPack = _mm256_setr_pd(1.0 / xInf, 1.0 / xSup, xInf * xInf, 0.0);
				__m256d constantsPrev = Prev(constantsPack);
				__m256d constantsNext = Next(constantsPack);

				STORE(constantsPrev);
				STORE(constantsNext);

				double xsm1Prev = constantsPrevMem[1];

				double xim1Next = constantsNextMem[0];
				double xi2Next = constantsNextMem[2];

				// === Part 1 Inf ===
				uint8_t part1InfConst = xsgm & xslz & (no & (ne | yslz) | ~po & pe) | xigm & yigz & po
					| xslm & (pe | yslz) | ~no & (xigm & xslo & ne | xsgo & yilz & ~ysgz)
					| xilm & (po & (xsgm & xslz & no | pe & (~no | xslz) | yigz) | ne & ~no);
				part1InfConst = ~part1InfConst;

				if (BOOL(part1InfConst)) // Part 1 inf is a constant value (no options and no pow)
				{
					double part1Inf;

					uint8_t isNI	= ~xslz & no;
					uint8_t isZ		= ~xslz & ysgz & ~po;
					uint8_t isO		= ~no & ~po;
					uint8_t isXI	= xigm & ~no | xilm & po;
					uint8_t isXSM1	= xslm | xsgm & no;

					if (BOOL(isNI)) part1Inf = -Infinity;
					else if (BOOL(isZ)) part1Inf = 0.0;
					else if (BOOL(isO)) part1Inf = 1.0;
					else if (BOOL(isXI)) part1Inf = xInf;
					else if (BOOL(isXSM1)) part1Inf = xsm1Prev;
					else part1Inf = -1.0;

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
							newInfs.SetInputsOption(writeIdx, true, xInf, yInfRound, BOOL(~yInfIsEven));
						else if (BOOL(option1IsXI))
							newInfs.SetConstantOption(writeIdx, true, xInf);
						else
							newInfs.SetInputsOption(writeIdx, true, xInf, ySupOdd, true);

						// == Option 2 ==
						// siO
						uint8_t option2IsSIO = ~xigm & ~xsgo & ne;
						uint8_t option2IsXSM1 = ~ne;
						uint8_t option2IsSIT = ~xigm & ~po;

						if (BOOL(option2IsSIO))
							newInfs.SetInputsOption(writeIdx, false, xSup, yInfOdd, true);
						else if (BOOL(option2IsXSM1))
							newInfs.SetConstantOption(writeIdx, false, xsm1Prev);
						else if (BOOL(option2IsSIT))
							newInfs.SetInputsOption(writeIdx, false, xSup, yInf, false);
						else
							newInfs.SetInputsOption(writeIdx, false, xSup, ySup, false);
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
						bool forceNegative = true;

						uint8_t inputYIsIT = xsgo & ~yigz & ~pe;
						uint8_t inputYIsIO = ~xilm & po & pe | xsgm & ne & no;
						if (BOOL(inputYIsIT)) // True yInf
						{
							inputY = yInf;
							forceNegative = false;
						}
						else
						{
							if (yInfRound == ySupRound) // y_
							{
								inputY = yInfRound;
								forceNegative = BOOL(~yInfIsEven);
							}
							else if (BOOL(inputYIsIO)) // Odd yInf
								inputY = yInfOdd;
							else // Odd ySup
								inputY = ySupOdd;
						}

						// Add to buffer
						newInfs.SetInputs(writeIdx, inputX, inputY, forceNegative);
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

					uint8_t isXI2	= xigm & ~xsgz & ~no & pe;
					uint8_t isZ		= ~xslz & ~xsgz & ~pe & (~xigm & po | ysgz & ~no);
					uint8_t isNO	= ~xilm & ~xigm & no & ~po | ~xsgm & po & (~xslm & ~no | ~xilm);
					uint8_t isXS	= po & (~xigm & xsgm & ~xsgz & ~pe | xslz & (~no | ne));
					uint8_t isXIM1	= xilm & ~xsgz & ~ne & po | no & (~po | xigm);
					uint8_t isI		= xsgz & yilz | ~xslz & ne;

					if (BOOL(isXI2)) part1Sup = xi2Next;
					else if (BOOL(isZ)) part1Sup = 0.0;
					else if (BOOL(isNO)) part1Sup = -1.0;
					else if (BOOL(isXS)) part1Sup = xSup;
					else if (BOOL(isXIM1)) part1Sup = xim1Next;
					else if (BOOL(isI)) part1Sup = Infinity;
					else part1Sup = 1.0;

					// Add to buffer
					newSups.SetConstant(writeIdx, part1Sup);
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

						if (BOOL(option1iio)) newSups.SetInputsOption(writeIdx, true, xInf, yInfOdd, true);
						if (BOOL(option1xim1)) newSups.SetConstantOption(writeIdx, true, xim1Next);
						if (BOOL(option1ise)) newSups.SetInputsOption(writeIdx, true, xInf, ySupEven, false);
						if (BOOL(option1iie)) newSups.SetInputsOption(writeIdx, true, xInf, yInfEven, false);
						if (BOOL(option1i_)) newSups.SetInputsOption(writeIdx, true, xInf, yInfRound, BOOL(~yInfIsEven));

						// == Option 2 ==
						uint8_t option2xs = ~pe;
						uint8_t option2sso = ~xsgo & ~yigz & pe;
						uint8_t option2sst = ~xigm & ~no;
						uint8_t option2sit = ~xsgo & ~no;

						if (BOOL(option2xs)) newSups.SetConstantOption(writeIdx, false, xSup);
						if (BOOL(option2sso)) newSups.SetInputsOption(writeIdx, false, xSup, ySupOdd, true);
						if (BOOL(option2sst)) newSups.SetInputsOption(writeIdx, false, xSup, ySup, false);
						if (BOOL(option2sit)) newSups.SetInputsOption(writeIdx, false, xSup, yInf, false);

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
						bool forceNegative = false;

						uint8_t yIssT = xsgo & ysgz & ~ne;
						uint8_t yIsiE = xigm & ~xslz & po & pe;
						uint8_t yIssE = ~xslz & po & pe;
						uint8_t yIsiT = xsgz & ysgz & ~ne & ~pe;
						uint8_t yIs_  = ~ne & ~po | ~no & ~pe;
						uint8_t yIsiO = ~xsgm | xilm & no;

						if (BOOL(yIssT)) inputY = ySup;
						else if (BOOL(yIsiE))	inputY = yInfEven;
						else if (BOOL(yIssE))	inputY = ySupEven;
						else if (BOOL(yIsiT))	inputY = yInf;
						else if (BOOL(yIs_))	{ inputY = yInfRound; forceNegative = BOOL(~yInfIsEven); }
						else if (BOOL(yIsiO))	{ inputY = yInfOdd; forceNegative = true; }
						else					{ inputY = ySupOdd; forceNegative = true; }

						// Add to buffer
						newSups.SetInputs(writeIdx, inputX, inputY, forceNegative);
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

					newInfs.SetConstant(writeIdx, part2Inf);
				}
				else
				{
					uint8_t hasOptions = ne & (xigm & xsgz & ~xsgo | xilm & (xsgm & pe | xsgo));

					if (BOOL(hasOptions))
					{
						// == Option 1 ==
						uint8_t option1iiE = ~xigm;
						if (BOOL(option1iiE)) newInfs.SetInputsOption(writeIdx, true, xInf, yInfEven, false);
						else newInfs.SetInputsOption(writeIdx, true, xInf, ySupEven, false);

						// == Option 2 ==
						uint8_t option2siT = ~xigm & ~pe;
						uint8_t option2ssT = ~xsgo & ~pe;
						uint8_t option2ssE = ~xsgo & ~yslz;

						if (BOOL(option2siT)) newInfs.SetInputsOption(writeIdx, false, xSup, yInf, false);
						else if (BOOL(option2ssT)) newInfs.SetInputsOption(writeIdx, false, xSup, ySup, false);
						else if (BOOL(option2ssE)) newInfs.SetInputsOption(writeIdx, false, xSup, ySupEven, false);
					}
					else
					{
						// X input
						uint8_t xIsI = ne & (~xsgo & ~pe | xilm);
						double inputX = (BOOL(xIsI)) ? xInf : xSup;

						// Y input
						double inputY;
						uint8_t yIsiE = xilm & ne | ~xsgm;
						uint8_t yIsiT = xsgo;
						uint8_t yIssT = ~xsgo & ~ne & ~pe;

						if (BOOL(yIsiE)) inputY = yInfEven;
						else if (BOOL(yIsiT)) inputY = yInf;
						else if (BOOL(yIssT)) inputY = ySup;
						else inputY = ySupEven;

						newInfs.SetInputs(writeIdx, inputX, inputY, false);
					}
				}

				// === Part 2 Sup ===
				uint8_t part2SupConst = xsgm & xslz & ne | xilm & pe | xslm & yslz | xigm & yigz;
				part2SupConst = ~part2SupConst;

				if (BOOL(part2SupConst))
				{
					uint8_t isI = xsgz | ~xslz & ne;
					double part2Sup = (BOOL(isI)) ? Infinity : 1;
					newSups.SetConstant(writeIdx, part2Sup);
				}
				else
				{
					uint8_t hasOptions = xilm & xsgm & ne & pe;
					if (BOOL(hasOptions))
					{
						newSups.SetInputsOption(writeIdx, true, xInf, ySupEven, false);
						newSups.SetInputsOption(writeIdx, false, xSup, yInfEven, false);
					}
					else
					{
						uint8_t isI = xilm & pe | ~ne;
						double inputX = (BOOL(isI)) ? xInf : xSup;

						uint8_t isIE = ~xilm | xsgm & ne;
						double inputY = (BOOL(isIE)) ? yInfEven : ySupEven;

						newSups.SetInputs(writeIdx, inputX, inputY, false);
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
// NOLINTEND(readability-function-cognitive-complexity)