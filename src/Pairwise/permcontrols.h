#pragma once
#include <array>
#include <utility>

template <size_t aNum, size_t bNum>
consteval std::array<std::pair<int32_t, int32_t>, 4> PairwisePermControls()
{
	std::array<std::pair<int32_t, int32_t>, 4> ret{ { { 0, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 } } };

	size_t idx = 0;
	for (size_t aIdx = 0; aIdx < aNum; aIdx++)
	{
		for (size_t bIdx = 0; bIdx < bNum; bIdx++)
		{
			ret[idx / 4].first |= (aIdx << ((idx % 4) * 2));
			ret[idx / 4].second |= (bIdx << ((idx % 4) * 2));
			idx++;
		}
	}

	return ret;
}