#pragma once
#include "unreachable.h"
#include "extract.h"
#include "../Double/dbl.h"

// SIMD helpers
#define PACK(a, b, c, d) _mm256_setr_pd(a, b, c, d)
#define DBL_TO_INT(x) _mm256_castpd_si256(x)
#define DBL_TO_FLT(p) _mm256_castpd_ps(p)
#define FLT_TO_DBL(p) _mm256_castps_pd(p)
#define INT_TO_DBL(x) _mm256_castsi256_pd(x)
#define DBL_TO_I64(p) _mm_cvtsi128_si64(_mm_castpd_si128(_mm256_castpd256_pd128(p)))
#define DBL_TO_I32(p) _mm_cvtsi128_si32(_mm_castpd_si128(_mm256_castpd256_pd128(p)))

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

#define CMPEQ_SD_TO_INT(a, b) _mm_extract_epi32(_mm_castpd_si128(_mm_cmpeq_sd(_mm256_castpd256_pd128(a), _mm256_castpd256_pd128(b))), 0)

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

#define DISPATCH_SCALAR(func, var)\
if (var.infs[0] == var.sups[0] && ((*(uint16_t*)&var.allDef == 0x101) & (var.intNum == 1)))\
    return intdbl::func(var.infs[0]);

#define DISPATCH_SCALAR2(func, var1, var2)\
static_assert(sizeof(bool) == 1);\
static_assert(offsetof(Interval, allCont) == offsetof(Interval, allDef) + 1);\
{\
    uint32_t xIsPoint = CMPEQ_SD_TO_INT(var1.infs, var1.sups);\
    uint32_t yIsPoint = CMPEQ_SD_TO_INT(var2.infs, var2.sups);\
    if (xIsPoint | yIsPoint)\
    {\
        xIsPoint &= ((*(uint16_t*)&var1.allDef == 0x101) & (var1.intNum == 1));\
        yIsPoint &= ((*(uint16_t*)&var2.allDef == 0x101) & (var2.intNum == 1));\
        uint32_t mask = (xIsPoint) | (yIsPoint << 1);\
        switch (mask)\
        {\
        default: unreachable;\
        case 3: return intdbl::func(EXTRACT(var1.infs, 0), EXTRACT(var2.infs, 0));\
        case 1: return func(EXTRACT(var1.infs, 0), var2);\
        case 2: return func(var1, EXTRACT(var2.infs, 0));\
        case 0:;\
        }\
    }\
}