#pragma once
#include <format>
#include <array>
#include <print>

#include <ValuePack.h>

#include "ThreeValuedBool.h"

namespace hotia
{
class Interval
{
protected:
	using PackTy = ValuePack<double, 4>;
	static constexpr size_t MaxInts = PackTy::Size();
	using ImmPair = std::pair<int32_t, int32_t>;

public:
	// Constructors
	Interval(double x);
	Interval(double inf, double sup);

	Interval operator+(const Interval& i) const;

	static void Testing();

protected:
	PackTy infs, sups;
	uint32_t intNum = 1;
	std::array<ThreeValuedBool, MaxInts> defined{ ThreeValuedBool{ true, true }, { true, true }, { true, true }, { true, true } };
	std::array<ThreeValuedBool, MaxInts> continuous{ ThreeValuedBool{ true, true }, { true, true }, { true, true }, { true, true } };

protected:
	// === Internal Constructors ===
	// Default constructor
	Interval();

	// Single interval constructor
	Interval(double inf, double sup, ThreeValuedBool def, ThreeValuedBool cont);

	// === Helper Functions ===
	ThreeValuedBool CombineDefined(ThreeValuedBool dom1, ThreeValuedBool dom2) const;

	// 2arg internals
	template <uint32_t SizeA, uint32_t SizeB>
	static consteval std::array<ImmPair, (SizeA* SizeB + 3) / 4> ComputePermutationControls();

	// Addition helper
	template <uint32_t SizeA, uint32_t SizeB>
	static void DoAdd(Interval& out, const Interval& a, const Interval& b);

	friend struct std::formatter<hotia::Interval>;
};

// Templated functions
template<uint32_t SizeA, uint32_t SizeB>
inline consteval std::array<Interval::ImmPair, (SizeA* SizeB + 3) / 4> Interval::ComputePermutationControls()
{
	std::array<ImmPair, (SizeA* SizeB + 3) / 4> ret;
	for (size_t i = 0; i < ret.size(); i++) ret[i] = { 0, 0 };

	uint32_t pairIndex = 0, internalPairIndex = 0;
	for (uint32_t aIdx = 0; aIdx < SizeA; aIdx++)
	{
		for (uint32_t bIdx = 0; bIdx < SizeB; bIdx++)
		{
			auto& pair = ret[pairIndex];

			pair.first += aIdx << (internalPairIndex * 2);
			pair.second += bIdx << (internalPairIndex * 2);

			internalPairIndex++;
			if (internalPairIndex == 4)
			{
				pairIndex++;
				internalPairIndex = 0;
			}
		}
	}

	return ret;
}

template<uint32_t SizeA, uint32_t SizeB>
inline void Interval::DoAdd(Interval& out, const Interval& a, const Interval& b)
{
	static constexpr uint32_t OutNum = (SizeA * SizeB + 3) / 4; // Multiply and ceil to nearest multiple of 4
	PackTy newInfs[OutNum], newSups[OutNum];

	static constexpr auto permControls = ComputePermutationControls<SizeA, SizeB>();

	ValuePack<double, 4> aPerm, bPerm;
	
	// Infs
	aPerm = _mm256_permute4x64_pd(a.infs.pack, permControls[0].first);
	bPerm = _mm256_permute4x64_pd(b.infs.pack, permControls[0].second);
	newInfs[0] = aPerm + bPerm;
	// Sups
	aPerm = _mm256_permute4x64_pd(a.sups.pack, permControls[0].first);
	bPerm = _mm256_permute4x64_pd(b.sups.pack, permControls[0].second);
	newSups[0] = aPerm + bPerm;

	if constexpr (OutNum >= 2)
	{
		// Infs
		aPerm = _mm256_permute4x64_pd(a.infs.pack, permControls[1].first);
		bPerm = _mm256_permute4x64_pd(b.infs.pack, permControls[1].second);
		newInfs[1] = aPerm + bPerm;
		// Sups
		aPerm = _mm256_permute4x64_pd(a.sups.pack, permControls[1].first);
		bPerm = _mm256_permute4x64_pd(b.sups.pack, permControls[1].second);
		newSups[1] = aPerm + bPerm;
	}
	if constexpr (OutNum >= 3)
	{
		// Infs
		aPerm = _mm256_permute4x64_pd(a.infs.pack, permControls[2].first);
		bPerm = _mm256_permute4x64_pd(b.infs.pack, permControls[2].second);
		newInfs[2] = aPerm + bPerm;
		// Sups
		aPerm = _mm256_permute4x64_pd(a.sups.pack, permControls[2].first);
		bPerm = _mm256_permute4x64_pd(b.sups.pack, permControls[2].second);
		newSups[2] = aPerm + bPerm;
	}
	if constexpr (OutNum >= 4)
	{
		// Infs
		aPerm = _mm256_permute4x64_pd(a.infs.pack, permControls[3].first);
		bPerm = _mm256_permute4x64_pd(b.infs.pack, permControls[3].second);
		newInfs[3] = aPerm + bPerm;
		// Sups
		aPerm = _mm256_permute4x64_pd(a.sups.pack, permControls[3].first);
		bPerm = _mm256_permute4x64_pd(b.sups.pack, permControls[3].second);
		newSups[3] = aPerm + bPerm;
	}

	// === Interval Reduction ===
	out.infs = newInfs[0];
	out.sups = newSups[0];
	out.intNum = 4;
}

} // End namespace hotia

// Formatter
template <>
struct std::formatter<hotia::Interval> : std::formatter<char>
{
	auto format(const hotia::Interval& i, format_context& ctx) const
	{
		auto it = ctx.out();
		for (uint32_t intIdx = 0; intIdx < i.intNum; intIdx++)
		{
			if (intIdx) *(it++) = '\n';
			it = std::format_to(it, "[{}, {}] d:{} c:{}", i.infs[intIdx], i.sups[intIdx], i.defined[intIdx], i.continuous[intIdx]);
		}
		return it;
	}
};