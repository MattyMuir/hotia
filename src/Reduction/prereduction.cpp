#include "prereduction.h"

#include "../Utility/extract.h"

namespace hotia
{

void PreReduction(Interval& x, Interval& y)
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

void ThreeReduce(__m256d& infs, __m256d& sups, std::array<Trinary, 4>& def)
{
	def[1] = Trinary::AndOr(def[1], def[2]);

	__m256d shuf;
	shuf = _mm256_permute4x64_pd(infs, 0b00'00'10'00);
	infs = _mm256_min_pd(infs, shuf);
	shuf = _mm256_permute4x64_pd(sups, 0b00'00'10'00);
	sups = _mm256_max_pd(sups, shuf);
}

void FourReduce(__m256d& infs, __m256d& sups, std::array<Trinary, 4>& def)
{
	def[2] = Trinary::AndOr(def[2], def[3]);

	__m256d shuf;
	shuf = _mm256_permute4x64_pd(infs, 0b00'11'01'00);
	infs = _mm256_min_pd(infs, shuf);
	shuf = _mm256_permute4x64_pd(sups, 0b00'11'01'00);
	sups = _mm256_max_pd(sups, shuf);
}

} // End namespace hotia