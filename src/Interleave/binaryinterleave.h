#pragma once
#include <cstring>
#include <immintrin.h>

#include "../Utility/macros.h"
#include "../Utility/unreachable.h"

namespace hotia
{

#define B _mm256_blend_pd
#define F _mm256_permute4x64_pd
#define P _mm256_permute_pd
#define FN(d) d = Functor{}(d)

template <typename Functor>
void BinaryInterleave(__m256d* outa0, __m256d* outa1, __m256d* outb0, __m256d* outb1,
    __m256d a0, __m256d a1, __m256d b0, __m256d b1, size_t aNum, size_t bNum)
{
    __m256d a0v, a1v, b0v, b1v;
    __m256d s0, s1, s2, s3;
    __m256d t;

    size_t nums = (bNum - 1) + (aNum - 1) * 4;
    switch (nums)
    {
    case 0b00'00:
        s0=a0;t=F(a1,0);s0=B(s0,t,2);t=F(b0,0);s0=B(s0,t,4);t=F(b1,0);s0=B(s0,t,8);
        FN(s0);
        a0v=s0;a1v=P(s0,11);b0v=F(s0,230);b1v=F(s0,231);
        break;
    case 0b00'01:
        s0=a0;t=F(a1,0);s0=B(s0,t,2);t=F(b0,68);s0=B(s0,t,12);s1=b1;
        FN(s0);FN(s1);
        a0v=s0;a1v=P(s0,11);b0v=F(s0,238);b1v=s1;
        break;
    case 0b00'10:
        s0=a0;t=F(b0,144);s0=B(s0,t,14);s1=a1;t=F(b1,144);s1=B(s1,t,14);
        FN(s0);FN(s1);
        a0v=s0;a1v=s1;b0v=F(s0,249);b1v=F(s1,249);
        break;
    case 0b00'11:
        s0=b0;s1=b1;s2=a0;t=F(a1,0);s2=B(s2,t,2);
        FN(s0);FN(s1);FN(s2);
        a0v=s2;a1v=P(s2,11);b0v=s0;b1v=s1;
        break;
    case 0b01'00:
        s0=a0;t=F(a1,68);s0=B(s0,t,12);s1=b0;t=F(b1,0);s1=B(s1,t,2);
        FN(s0);FN(s1);
        a0v=s0;a1v=F(s0,238);b0v=s1;b1v=P(s1,11);
        break;
    case 0b01'01:
        s0=a0;t=F(a1,68);s0=B(s0,t,12);s1=b0;t=F(b1,68);s1=B(s1,t,12);
        FN(s0);FN(s1);
        a0v=s0;a1v=F(s0,238);b0v=s1;b1v=F(s1,238);
        break;
    case 0b01'10:
        s0=a0;t=F(a1,68);s0=B(s0,t,12);s1=b0;t=F(b1,0);s1=B(s1,t,8);s2=F(b1,233);
        FN(s0);FN(s1);FN(s2);
        a0v=s0;a1v=F(s0,238);b0v=s1;b1v=F(s1,231);t=F(s2,208);b1v=B(b1v,t,6);
        break;
    case 0b01'11:
        s0=a0;t=F(a1,68);s0=B(s0,t,12);s1=b0;s2=b1;
        FN(s0);FN(s1);FN(s2);
        a0v=s0;a1v=F(s0,238);b0v=s1;b1v=s2;
        break;
    case 0b10'00:
        s0=a0;t=F(b0,0);s0=B(s0,t,8);s1=a1;t=F(b1,0);s1=B(s1,t,8);
        FN(s0);FN(s1);
        a0v=s0;a1v=s1;b0v=F(s0,231);b1v=F(s1,231);
        break;
    case 0b10'01:
        s0=a0;t=F(a1,0);s0=B(s0,t,8);s1=F(a1,233);t=F(b0,68);s1=B(s1,t,12);s2=b1;
        FN(s0);FN(s1);FN(s2);
        a0v=s0;a1v=F(s0,231);t=F(s1,208);a1v=B(a1v,t,6);b0v=F(s1,238);b1v=s2;
        break;
    case 0b10'10:
        s0=a0;t=F(a1,0);s0=B(s0,t,8);s1=F(a1,233);t=F(b0,68);s1=B(s1,t,12);s2=F(b0,230);t=F(b1,144);s2=B(s2,t,14);
        FN(s0);FN(s1);FN(s2);
        a0v=s0;a1v=F(s0,231);t=F(s1,208);a1v=B(a1v,t,6);b0v=F(s1,238);t=F(s2,0);b0v=B(b0v,t,4);b1v=F(s2,249);
        break;
    case 0b10'11:
        s0=b0;s1=b1;s2=a0;t=F(a1,0);s2=B(s2,t,8);s3=F(a1,233);
        FN(s0);FN(s1);FN(s2);FN(s3);
        a0v=s2;a1v=F(s2,231);t=F(s3,208);a1v=B(a1v,t,6);b0v=s0;b1v=s1;
        break;
    case 0b11'00:
        s0=a0;s1=a1;s2=b0;t=F(b1,0);s2=B(s2,t,2);
        FN(s0);FN(s1);FN(s2);
        a0v=s0;a1v=s1;b0v=s2;b1v=P(s2,11);
        break;
    case 0b11'01:
        s0=a0;s1=a1;s2=b0;t=F(b1,68);s2=B(s2,t,12);
        FN(s0);FN(s1);FN(s2);
        a0v=s0;a1v=s1;b0v=s2;b1v=F(s2,238);
        break;
    case 0b11'10:
        s0=a0;s1=a1;s2=b0;t=F(b1,0);s2=B(s2,t,8);s3=F(b1,233);
        FN(s0);FN(s1);FN(s2);FN(s3);
        a0v=s0;a1v=s1;b0v=s2;b1v=F(s2,231);t=F(s3,208);b1v=B(b1v,t,6);
        break;
    case 0b11'11:
        s0=a0;s1=a1;s2=b0;s3=b1;
        FN(s0);FN(s1);FN(s2);FN(s3);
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

#undef B
#undef F
#undef P
#undef FN

} // End namespace hotia