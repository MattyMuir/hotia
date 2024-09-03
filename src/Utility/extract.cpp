#include "../Utility/extract.h"

namespace hotia
{

double ExtractFromArray(const __m256d* arr, size_t idx)
{
    //return EXTRACT(arr[idx / 4], idx % 4);
    double* ptr = (double*)arr;
    return ptr[idx];
}

} // End namespace hotia