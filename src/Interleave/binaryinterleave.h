#pragma once
#include <cstring>
#include <immintrin.h>

#include "../Utility/macros.h"
#include "../Utility/unreachable.h"

namespace hotia
{

template <typename Functor>
void BinaryInterleave(__m256d* outa0, __m256d* outa1, __m256d* outb0, __m256d* outb1,
    __m256d a0, __m256d a1, __m256d b0, __m256d b1, size_t aNum, size_t bNum)
{
    __m256d z = _mm256_setzero_pd();
    __m256d a0v = z, a1v = z, b0v = z, b1v = z;
    __m256d s0, s1, s2, s3;
    __m256d t;

    size_t nums = (bNum - 1) + (aNum - 1) * 4;
    switch (nums)
    {
    case 0b00'00:
        s0=a0;t=_mm256_permute4x64_pd(a1,0);s0=_mm256_blend_pd(s0,t,2);t=_mm256_permute4x64_pd(b0,0);s0=_mm256_blend_pd(s0,t,4);t=_mm256_permute4x64_pd(b1,0);
        s0=_mm256_blend_pd(s0,t,8);
        s0=Functor{}(s0);
        a0v=s0;a1v=_mm256_permute_pd(s0,11);b0v=_mm256_permute4x64_pd(s0,230);b1v=_mm256_permute4x64_pd(s0,231);
        break;
    case 0b00'01:
        s0=a0;t=_mm256_permute4x64_pd(a1,0);s0=_mm256_blend_pd(s0,t,2);t=_mm256_permute4x64_pd(b0,68);s0=_mm256_blend_pd(s0,t,12);s1=b1;
        s0=Functor{}(s0);s1=Functor{}(s1);
        a0v=s0;a1v=_mm256_permute_pd(s0,11);b0v=_mm256_permute4x64_pd(s0,238);b1v=s1;
        break;
    case 0b00'10:
        s0=a0;t=_mm256_permute4x64_pd(a1,0);s0=_mm256_blend_pd(s0,t,2);t=_mm256_permute4x64_pd(b0,68);s0=_mm256_blend_pd(s0,t,12);s1=_mm256_permute4x64_pd(b0,230);
        t=_mm256_permute4x64_pd(b1,144);s1=_mm256_blend_pd(s1,t,14);
        s0=Functor{}(s0);s1=Functor{}(s1);
        a0v=s0;a1v=_mm256_permute_pd(s0,11);b0v=_mm256_permute4x64_pd(s0,238);t=_mm256_permute4x64_pd(s1,0);b0v=_mm256_blend_pd(b0v,t,4);b1v=_mm256_permute4x64_pd(s1,249);
        break;
    case 0b00'11:
        s0=a0;t=_mm256_permute4x64_pd(a1,0);s0=_mm256_blend_pd(s0,t,2);t=_mm256_permute4x64_pd(b0,68);s0=_mm256_blend_pd(s0,t,12);s1=_mm256_permute4x64_pd(b0,238);
        t=_mm256_permute4x64_pd(b1,68);s1=_mm256_blend_pd(s1,t,12);s2=_mm256_permute4x64_pd(b1,238);
        s0=Functor{}(s0);s1=Functor{}(s1);s2=Functor{}(s2);
        a0v=s0;a1v=_mm256_permute_pd(s0,11);b0v=_mm256_permute4x64_pd(s0,238);t=_mm256_permute4x64_pd(s1,68);b0v=_mm256_blend_pd(b0v,t,12);
        b1v=_mm256_permute4x64_pd(s1,238);t=_mm256_permute4x64_pd(s2,68);b1v=_mm256_blend_pd(b1v,t,12);
        break;
    case 0b01'00:
        s0=a0;t=_mm256_permute4x64_pd(a1,68);s0=_mm256_blend_pd(s0,t,12);s1=b0;t=_mm256_permute4x64_pd(b1,0);s1=_mm256_blend_pd(s1,t,2);
        s0=Functor{}(s0);s1=Functor{}(s1);
        a0v=s0;a1v=_mm256_permute4x64_pd(s0,238);b0v=s1;b1v=_mm256_permute_pd(s1,11);
        break;
    case 0b01'01:
        s0=a0;t=_mm256_permute4x64_pd(a1,68);s0=_mm256_blend_pd(s0,t,12);s1=b0;t=_mm256_permute4x64_pd(b1,68);s1=_mm256_blend_pd(s1,t,12);
        s0=Functor{}(s0);s1=Functor{}(s1);
        a0v=s0;a1v=_mm256_permute4x64_pd(s0,238);b0v=s1;b1v=_mm256_permute4x64_pd(s1,238);
        break;
    case 0b01'10:
        s0=a0;t=_mm256_permute4x64_pd(a1,68);s0=_mm256_blend_pd(s0,t,12);s1=b0;t=_mm256_permute4x64_pd(b1,0);s1=_mm256_blend_pd(s1,t,8);s2=_mm256_permute4x64_pd(b1,233);
        s0=Functor{}(s0);s1=Functor{}(s1);s2=Functor{}(s2);
        a0v=s0;a1v=_mm256_permute4x64_pd(s0,238);b0v=s1;b1v=_mm256_permute4x64_pd(s1,231);t=_mm256_permute4x64_pd(s2,208);b1v=_mm256_blend_pd(b1v,t,6);
        break;
    case 0b01'11:
        s0=a0;t=_mm256_permute4x64_pd(a1,68);s0=_mm256_blend_pd(s0,t,12);s1=b0;s2=b1;
        s0=Functor{}(s0);s1=Functor{}(s1);s2=Functor{}(s2);
        a0v=s0;a1v=_mm256_permute4x64_pd(s0,238);b0v=s1;b1v=s2;
        break;
    case 0b10'00:
        s0=a0;t=_mm256_permute4x64_pd(a1,0);s0=_mm256_blend_pd(s0,t,8);s1=_mm256_permute4x64_pd(a1,233);t=_mm256_permute4x64_pd(b0,0);s1=_mm256_blend_pd(s1,t,4);
        t=_mm256_permute4x64_pd(b1,0);s1=_mm256_blend_pd(s1,t,8);
        s0=Functor{}(s0);s1=Functor{}(s1);
        a0v=s0;a1v=_mm256_permute4x64_pd(s0,231);t=_mm256_permute4x64_pd(s1,208);a1v=_mm256_blend_pd(a1v,t,6);b0v=_mm256_permute4x64_pd(s1,230);
        b1v=_mm256_permute4x64_pd(s1,231);
        break;
    case 0b10'01:
        s0=a0;t=_mm256_permute4x64_pd(a1,0);s0=_mm256_blend_pd(s0,t,8);s1=_mm256_permute4x64_pd(a1,233);t=_mm256_permute4x64_pd(b0,68);s1=_mm256_blend_pd(s1,t,12);s2=b1;
        s0=Functor{}(s0);s1=Functor{}(s1);s2=Functor{}(s2);
        a0v=s0;a1v=_mm256_permute4x64_pd(s0,231);t=_mm256_permute4x64_pd(s1,208);a1v=_mm256_blend_pd(a1v,t,6);b0v=_mm256_permute4x64_pd(s1,238);b1v=s2;
        break;
    case 0b10'10:
        s0=a0;t=_mm256_permute4x64_pd(a1,0);s0=_mm256_blend_pd(s0,t,8);s1=_mm256_permute4x64_pd(a1,233);t=_mm256_permute4x64_pd(b0,68);s1=_mm256_blend_pd(s1,t,12);
        s2=_mm256_permute4x64_pd(b0,230);t=_mm256_permute4x64_pd(b1,144);s2=_mm256_blend_pd(s2,t,14);
        s0=Functor{}(s0);s1=Functor{}(s1);s2=Functor{}(s2);
        a0v=s0;a1v=_mm256_permute4x64_pd(s0,231);t=_mm256_permute4x64_pd(s1,208);a1v=_mm256_blend_pd(a1v,t,6);b0v=_mm256_permute4x64_pd(s1,238);
        t=_mm256_permute4x64_pd(s2,0);b0v=_mm256_blend_pd(b0v,t,4);b1v=_mm256_permute4x64_pd(s2,249);
        break;
    case 0b10'11:
        s0=a0;t=_mm256_permute4x64_pd(a1,0);s0=_mm256_blend_pd(s0,t,8);s1=_mm256_permute4x64_pd(a1,233);t=_mm256_permute4x64_pd(b0,68);s1=_mm256_blend_pd(s1,t,12);
        s2=_mm256_permute4x64_pd(b0,238);t=_mm256_permute4x64_pd(b1,68);s2=_mm256_blend_pd(s2,t,12);s3=_mm256_permute4x64_pd(b1,238);
        s0=Functor{}(s0);s1=Functor{}(s1);s2=Functor{}(s2);s3=Functor{}(s3);
        a0v=s0;a1v=_mm256_permute4x64_pd(s0,231);t=_mm256_permute4x64_pd(s1,208);a1v=_mm256_blend_pd(a1v,t,6);b0v=_mm256_permute4x64_pd(s1,238);
        t=_mm256_permute4x64_pd(s2,68);b0v=_mm256_blend_pd(b0v,t,12);b1v=_mm256_permute4x64_pd(s2,238);t=_mm256_permute4x64_pd(s3,68);b1v=_mm256_blend_pd(b1v,t,12);
        break;
    case 0b11'00:
        s0=a0;s1=a1;s2=b0;t=_mm256_permute4x64_pd(b1,0);s2=_mm256_blend_pd(s2,t,2);
        s0=Functor{}(s0);s1=Functor{}(s1);s2=Functor{}(s2);
        a0v=s0;a1v=s1;b0v=s2;b1v=_mm256_permute_pd(s2,11);
        break;
    case 0b11'01:
        s0=a0;s1=a1;s2=b0;t=_mm256_permute4x64_pd(b1,68);s2=_mm256_blend_pd(s2,t,12);
        s0=Functor{}(s0);s1=Functor{}(s1);s2=Functor{}(s2);
        a0v=s0;a1v=s1;b0v=s2;b1v=_mm256_permute4x64_pd(s2,238);
        break;
    case 0b11'10:
        s0=a0;s1=a1;s2=b0;t=_mm256_permute4x64_pd(b1,0);s2=_mm256_blend_pd(s2,t,8);s3=_mm256_permute4x64_pd(b1,233);
        s0=Functor{}(s0);s1=Functor{}(s1);s2=Functor{}(s2);s3=Functor{}(s3);
        a0v=s0;a1v=s1;b0v=s2;b1v=_mm256_permute4x64_pd(s2,231);t=_mm256_permute4x64_pd(s3,208);b1v=_mm256_blend_pd(b1v,t,6);
        break;
    case 0b11'11:
        s0=a0;s1=a1;s2=b0;s3=b1;
        s0=Functor{}(s0);s1=Functor{}(s1);s2=Functor{}(s2);s3=Functor{}(s3);
        a0v=s0;a1v=s1;b0v=s2;b1v=s3;
        break;
    default: unreachable;
    }

    // Return
    *outa0 = a0v;
    *outa1 = a1v;
    *outb0 = b0v;
    *outb1 = b1v;
}

} // End namespace hotia