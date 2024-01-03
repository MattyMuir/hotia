#include "../Utility/extract.h"

namespace hotia
{

double ExtractFromArray(const __m256d* arr, size_t idx)
{
    //return EXTRACT(arr[idx / 4], idx % 4);
    double* ptr = (double*)arr;
    return ptr[idx];
}

double ExtractFromArray(const PackArray<4>& arr, size_t idx)
{
    return EXTRACT(arr[idx / 4], idx % 4);
}

} // End namespace hotia