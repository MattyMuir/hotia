#pragma once

// SIMD helpers
#define PACK(a, b, c, d) _mm256_setr_pd(a, b, c, d)
#define DBL_TO_INT(x) _mm256_castpd_si256(x)
#define DBL_TO_FLT(p) _mm256_castpd_ps(p)
#define FLT_TO_DBL(p) _mm256_castps_pd(p)
#define INT_TO_DBL(x) _mm256_castsi256_pd(x)

#define STORE(var) double var##Mem[4]; _mm256_storeu_pd(var##Mem, var)
#define STOREN(var, name) double name##Mem[4]; _mm256_storeu_pd(name##Mem, var)

#define NONE(p) _mm256_testz_pd(p, p)
#define ALL(p) _mm256_testc_pd(p, _mm256_cmp_pd(p, p, EQUAL))
#define ANY(p) !_mm256_testz_pd(p, p)
#define SIZED_NONE(p, num) (bool)((_mm256_movemask_pd(p) & ((1 << num) - 1)) == 0)
#define SIZED_ANY(p, num) (bool)(_mm256_movemask_pd(p) & ((1 << num) - 1))
#define SIZED_ALL(p, num) (bool)((_mm256_movemask_pd(p) & ((1 << num) - 1)) == ((1 << num) - 1))

#define ALL_ONE _mm256_cmp_pd(_mm256_setzero_pd(), _mm256_setzero_pd(), 0x0)
#define NOT(p) _mm256_andnot_pd(p, ALL_ONE)

// Comparison
#define EQUAL 0x0
#define UNORDERED 0x3
#define NOT_EQUAL 0xC
#define LESS 0x11
#define LESS_EQUAL 0x12
#define GREATER 0x1E
#define GREATER_EQUAL 0x1D
#define EQUAL_NAN_TRUE 0x8

// Function utilities
#define HANDLE_EMPTY(var) if (var.Num() == 0) return Interval::Empty();
#define HANDLE_EMPTY2(var1, var2) if (var1.Num() == 0 || var2.Num() == 0) return Interval::Empty();