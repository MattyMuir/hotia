#pragma once
#include <array>
#include <immintrin.h>
#include "PackArray.h"

namespace hotia
{

PackArray<4> SimdSort(const PackArray<4>& arr, size_t num);

PackArray<4> Sort2(const PackArray<4>& arr);
PackArray<4> Sort3(const PackArray<4>& arr);
PackArray<4> Sort4(const PackArray<4>& arr);
PackArray<4> Sort6(const PackArray<4>& arr);
PackArray<4> Sort8(const PackArray<4>& arr);
PackArray<4> Sort9(const PackArray<4>& arr);
PackArray<4> Sort12(const PackArray<4>& arr);
PackArray<4> Sort16(const PackArray<4>& arr);

} // End namespace hotia