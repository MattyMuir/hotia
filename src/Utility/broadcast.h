#include <cstddef>
#include <cstdint>
#include <immintrin.h>

namespace hotia
{

template <size_t Pos>
consteval int32_t GetRepPermute()
{
    int32_t ret = 0;
    for (size_t i = 0; i < 4; i++)
        ret = (ret << 2) | Pos;
    return ret;
}

template <size_t Pos>
inline __m256d PackBroadcast(__m256d p)
{
    static constexpr int32_t imm = GetRepPermute<Pos>();
    return _mm256_permute4x64_pd(p, imm);
}

} // End namespace hotia