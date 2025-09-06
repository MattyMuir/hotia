#include "compress.h"

#include "../Utility/macros.h"

namespace hotia
{

std::array<Trinary, 4> CompressTrinaries(std::array<Trinary, 4> x, uint32_t mask)
{
	// Expand each bit in mask to fill a byte
	uint32_t extMask = _pdep_u32(mask, 0x01010101) * 255;

	// Cast and compress
	uint32_t punn = std::bit_cast<uint32_t>(x);
	uint32_t res = _pext_u32(punn, extMask);

	return std::bit_cast<std::array<Trinary, 4>>(res);
}

static inline __m256i BytesToPack(uint64_t bytesInt)
{
	__m128i bytes = _mm_cvtsi64_si128(bytesInt);
	__m256i bytesExt = _mm256_cvtepi8_epi32(bytes);
	return bytesExt;
}

static inline __m256i GetCompressPerm(uint32_t mask)
{
	// Extend each bit in mask to fill two bytes
	uint64_t extMask = _pdep_u64(mask, 0x00'01'00'01'00'01'00'01) * 65535;

	// Calculate perm
	const uint64_t identityPerm = 0x07'06'05'04'03'02'01'00;
	uint64_t permBytes = _pext_u64(identityPerm, extMask);

	// Convert bytes to pack
	__m256i perm = BytesToPack(permBytes);
	return perm;
}

void CompressInterval(__m256d* newInfs, __m256d* newSups, std::array<Trinary, 4>* newDef, __m256d infs, __m256d sups, std::array<Trinary, 4> def, uint32_t mask)
{
	// Compress packs
	__m256i perm = GetCompressPerm(mask);
	__m256d compressedInfs = FLT_TO_DBL(_mm256_permutevar8x32_ps(DBL_TO_FLT(infs), perm));
	__m256d compressedSups = FLT_TO_DBL(_mm256_permutevar8x32_ps(DBL_TO_FLT(sups), perm));

	// Compress def
	auto compressedDef = CompressTrinaries(def, mask);

	// Return
	*newInfs = compressedInfs;
	*newSups = compressedSups;
	*newDef = compressedDef;
}

Interval CompressInterval(const Interval& x, __m256d mask)
{
	Interval ret;
	uint32_t iMask = _mm256_movemask_pd(mask) & ((1 << x.intNum) - 1);
	CompressInterval(&ret.infs, &ret.sups, &ret.def, x.infs, x.sups, x.def, iMask);
	ret.intNum = std::popcount(iMask);
	return ret;
}

} // End namespace hotia