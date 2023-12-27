#pragma once
#include <immintrin.h>

namespace hotia
{

void SimdSort(__m256d* out, const __m256d* arr, size_t num);

void Sort1(__m256d* out, const __m256d* arr);
void Sort2(__m256d* out, const __m256d* arr);
void Sort3(__m256d* out, const __m256d* arr);
void Sort4(__m256d* out, const __m256d* arr);
void Sort5(__m256d* out, const __m256d* arr);
void Sort6(__m256d* out, const __m256d* arr);
void Sort7(__m256d* out, const __m256d* arr);
void Sort8(__m256d* out, const __m256d* arr);
void Sort9(__m256d* out, const __m256d* arr);
void Sort12(__m256d* out, const __m256d* arr);
void Sort16(__m256d* out, const __m256d* arr);

} // End namespace hotia