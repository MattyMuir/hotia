#include "../Utility/extract.h"

namespace hotia
{

double ExtractFromArray(const __m256d* arr, size_t idx)
{
#ifndef __clang__
    return arr[idx / 4].m256d_f64[idx % 4];
#else
    return arr[idx / 4][idx % 4];
#endif
}

double ExtractFromArray(const PackArray<4>& arr, size_t idx)
{
#ifndef __clang__
    return arr[idx / 4].m256d_f64[idx % 4];
#else
    return arr[idx / 4][idx % 4];
#endif
}

} // End namespace hotia