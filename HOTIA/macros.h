#pragma once

#define PACK(a, b, c, d) _mm256_setr_pd(a, b, c, d)

#define STORE(var) double var##Mem[4]; _mm256_storeu_pd(var##Mem, var)