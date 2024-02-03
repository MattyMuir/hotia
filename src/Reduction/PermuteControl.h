#pragma once
#include <array>
#include <immintrin.h>

namespace hotia
{

class PermuteControl
{
public:
    consteval void Set(size_t idx, size_t val)
    {
        data[idx * 2] = (uint32_t)(val * 2);
        data[idx * 2 + 1] = (uint32_t)(val * 2 + 1);
    }
    const __m256i* Data() const
    {
        return (__m256i*)data.data();
    }

protected:
    std::array<uint32_t, 8> data;
};

} // End namespace hotia