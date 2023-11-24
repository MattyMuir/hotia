#include "extract.h"

namespace hotia
{

double ExtractFromArray(const __m256d* arr, size_t idx)
{
    return arr[idx / 4].m256d_f64[idx % 4];
}

double ExtractFromArray(const std::array<__m256d, 4>& arr, size_t idx)
{
    return arr[idx / 4].m256d_f64[idx % 4];
}

} // End namespace hotia