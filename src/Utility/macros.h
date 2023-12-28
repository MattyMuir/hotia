#pragma once

// SIMD helpers
#define PACK1(a) _mm256_set1_pd(a)
#define PACK(a, b, c, d) _mm256_setr_pd(a, b, c, d)
#define TO_INT(x) _mm256_castpd_si256(x)
#define TO_DOUBLE(x) _mm256_castsi256_pd(x)

#define STORE(var) double var##Mem[4]; _mm256_storeu_pd(var##Mem, var)

// Constants
#define ZERO _mm256_setzero_pd()

// Comparison
#define EQUAL 0x0
#define LESS 0x11
#define LESS_EQUAL 0x12
#define GREATER 0x1E
#define GREATER_EQUAL 0x1D

#define CMP(x, y, op) _mm256_cmp_pd(x, y, op)