#pragma once
#include <immintrin.h>

template <size_t Size>
struct PackArray
{
	alignas(32) __m256d packs[Size];

	static consteval size_t size()
	{
		return Size;
	}

	__m256d& operator[](size_t idx)
	{
		return packs[idx];
	}

	const __m256d& operator[](size_t idx) const
	{
		return packs[idx];
	}

	__m256d* data()
	{
		return packs;
	}

	const __m256d* data() const
	{
		return packs;
	}

	__m256d* begin()
	{
		return packs;
	}

	__m256d* end()
	{
		return packs + Size;
	}
};