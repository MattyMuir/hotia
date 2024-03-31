#include "simdsort.h"

#include <limits>
#include <cassert>

#include "../Utility/unreachable.h"

#define B _mm256_blend_pd
#define I _mm256_min_pd
#define F _mm256_permute4x64_pd
#define A _mm256_max_pd
#define P _mm256_permute_pd

static constexpr double Inf = std::numeric_limits<double>::infinity();

namespace hotia
{

void SimdSort(__m256d* out, const __m256d* arr, size_t num)
{
	switch (num)
	{
	case 1: Sort1(out, arr); break;
	case 2: Sort2(out, arr); break;
	case 3: Sort3(out, arr); break;
	case 4: Sort4(out, arr); break;
	case 5: Sort5(out, arr); break;
	case 6: Sort6(out, arr); break;
	case 7: Sort7(out, arr); break;
	case 8: Sort8(out, arr); break;
	case 9: Sort9(out, arr); break;
	case 10: Sort10(out, arr); break;
	case 11: Sort11(out, arr); break;
	case 12: Sort12(out, arr); break;
	case 13: Sort13(out, arr); break;
	case 14: Sort14(out, arr); break;
	case 15: Sort15(out, arr); break;
	case 16: Sort16(out, arr); break;
#ifdef HOTIA_DEBUG
	default: assert(false);
#else
	default: unreachable;
#endif
	}
}

void Sort1(__m256d* out, const __m256d* arr)
{
	out[0] = arr[0];
}

void Sort2(__m256d* out, const __m256d* arr)
{
	__m256d x0 = arr[0];
	__m256d y0, t;

	t=P(x0,9);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,2);

	out[0] = y0;
}

void Sort3(__m256d* out, const __m256d* arr)
{
	__m256d x0 = arr[0];
	__m256d y0, t;

	t=F(x0,198);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);t=P(y0,9);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,2);t=F(x0,216);
	y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);

	out[0] = y0;
}

void Sort4(__m256d* out, const __m256d* arr)
{
	__m256d x0 = arr[0];
	__m256d y0, t;

	t=F(x0,78);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,12);t=P(y0,5);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,10);t=F(x0,216);
	y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);

	out[0] = y0;
}

void Sort5(__m256d* out, const __m256d* arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d y0, y1, t;

	t=F(x0,39);y0=P(x1,8);t=B(t,y0,2);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);t=P(x0,11);y1=A(x1,t);y1=B(x1,y1,1);
	t=F(y0,78);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,12);x1=y1;t=P(x0,9);y0=F(x1,196);t=B(t,y0,4);y0=I(x0,t);t=A(x0,t);
	y0=B(y0,t,2);t=F(x0,230);y1=A(x1,t);y1=B(x1,y1,1);t=F(y0,216);x0=F(y1,36);t=B(t,x0,8);x0=I(y0,t);t=A(y0,t);
	x0=B(x0,t,4);t=F(y0,231);x1=A(y1,t);x1=B(y1,x1,1);t=P(x0,6);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);y1=x1;

	out[0] = y0;
	out[1] = y1;
}

void Sort6(__m256d* out, const __m256d* arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d y0, y1, t;

	t=F(x1,197);y0=F(x0,108);t=B(t,y0,10);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);t=F(x0,226);y1=A(x1,t);y1=B(x1,y1,3);
	t=F(y0,216);x0=F(y1,36);t=B(t,x0,8);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,4);t=F(y0,231);x1=A(y1,t);x1=B(y1,x1,1);
	t=F(x0,39);y0=F(x1,212);t=B(t,y0,4);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);t=F(x0,232);y1=A(x1,t);y1=B(x1,y1,2);
	t=P(y0,5);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,10);t=P(y1,9);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,2);t=F(x0,216);
	y0=F(x1,36);t=B(t,y0,8);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);t=F(x0,231);y1=A(x1,t);y1=B(x1,y1,1);

	out[0] = y0;
	out[1] = y1;
}

void Sort7(__m256d* out, const __m256d* arr)
{
	alignas(32) __m256d arrCopy[2];
	arrCopy[0] = arr[0];
	arrCopy[1] = arr[1];
	__m256d infinityPack = _mm256_set1_pd(Inf);
	arrCopy[1] = _mm256_blend_pd(arrCopy[1], infinityPack, 0b1000);

	Sort8(out, arrCopy);
}

void Sort8(__m256d* out, const __m256d* arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d y0, y1, t;

	t=F(x0,78);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,12);t=F(x1,78);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,12);x0=I(y0,y1);
	x1=A(y1,y0);t=P(x0,5);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,10);t=P(x1,5);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,10);
	t=F(y1,68);x0=I(y0,t);x0=B(x0,y0,3);t=F(y0,238);x1=A(y1,t);x1=B(y1,x1,3);t=P(x1,0);y0=I(x0,t);y0=B(y0,x0,5);
	t=P(x0,15);y1=A(x1,t);y1=B(x1,y1,5);t=F(y0,216);x0=F(y1,36);t=B(t,x0,8);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,4);
	t=F(y0,231);x1=F(y1,216);t=B(t,x1,14);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,5);

	out[0] = x0;
	out[1] = x1;
}

void Sort9(__m256d* out, const __m256d* arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d x2 = arr[2];
	__m256d y0, y1, y2, t;

	t=F(x0,39);y0=F(x1,220);t=B(t,y0,6);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);t=F(x0,104);t=B(t,x2,1);t=B(t,x1,4);
	y1=I(x1,t);t=A(x1,t);y1=B(y1,t,10);y2=A(x2,x1);y2=B(x2,y2,1);t=F(y1,199);x0=F(y2,36);t=B(t,x0,8);x0=I(y0,t);
	x0=B(x0,y0,2);t=F(y0,38);x1=F(y1,216);t=B(t,x1,6);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,13);t=F(y0,231);x2=A(y2,t);
	x2=B(y2,x2,1);t=F(x0,78);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,12);t=P(x1,9);y1=F(x2,36);t=B(t,y1,8);y1=I(x1,t);
	t=A(x1,t);y1=B(y1,t,2);t=F(x1,231);y2=A(x2,t);y2=B(x2,y2,1);t=P(y1,0);x0=I(y0,t);x0=B(x0,y0,5);t=P(y0,15);
	x1=F(y1,108);t=B(t,x1,10);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,13);x2=y2;t=P(x0,9);y0=F(x1,68);t=B(t,y0,12);
	y0=I(x0,t);t=A(x0,t);y0=B(y0,t,2);t=F(x0,238);y1=F(x2,196);t=B(t,y1,4);t=B(t,x1,8);y1=I(x1,t);t=A(x1,t);
	y1=B(y1,t,3);t=F(x1,230);y2=A(x2,t);y2=B(x2,y2,1);t=P(y0,6);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,8);t=P(y1,5);
	x1=I(y1,t);t=A(y1,t);x1=B(x1,t,10);x2=y2;t=F(x0,216);y0=F(x1,36);t=B(t,y0,8);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);
	t=F(x0,231);y1=F(x1,216);t=B(t,y1,14);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,5);y2=x2;

	out[0] = y0;
	out[1] = y1;
	out[2] = y2;
}

void Sort10(__m256d* out, const __m256d* arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d x2 = arr[2];
	__m256d y0, y1, y2, t;

	t=P(x0,9);y0=F(x1,148);t=B(t,y0,12);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,2);t=F(x1,39);y1=F(x0,248);t=B(t,y1,6);
	y1=I(x1,t);t=A(x1,t);y1=B(y1,t,14);t=P(x2,9);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,2);t=F(y1,198);x0=F(y2,96);
	t=B(t,x0,10);x0=I(y0,t);t=F(y0,198);x1=F(y1,108);t=B(t,x1,10);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,13);t=F(y0,237);
	x2=A(y2,t);x2=B(y2,x2,3);t=F(x0,78);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,12);t=P(x1,9);y1=F(x2,68);t=B(t,y1,12);
	y1=I(x1,t);t=A(x1,t);y1=B(y1,t,2);t=F(x1,238);y2=A(x2,t);y2=B(x2,y2,3);t=P(y0,9);x0=F(y1,116);t=B(t,x0,12);
	x0=I(y0,t);t=A(y0,t);x0=B(x0,t,2);t=F(y1,198);x1=F(y0,172);t=B(t,x1,10);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,14);
	t=P(y2,9);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,2);t=F(x0,216);y0=F(x1,36);t=B(t,y0,8);y0=I(x0,t);t=A(x0,t);
	y0=B(y0,t,4);t=F(x0,231);y1=F(x1,216);t=B(t,y1,6);y1=F(x2,36);t=B(t,y1,8);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,5);
	t=F(x1,231);y2=A(x2,t);y2=B(x2,y2,1);t=F(y0,108);x0=F(y1,196);t=B(t,x0,4);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,8);
	t=F(y0,230);x1=F(y1,108);t=B(t,x1,10);x1=F(y2,196);t=B(t,x1,4);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,9);t=F(y1,230);
	x2=A(y2,t);x2=B(y2,x2,1);t=P(x0,6);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);t=P(x1,5);y1=I(x1,t);t=A(x1,t);
	y1=B(y1,t,10);y2=x2;

	out[0] = y0;
	out[1] = y1;
	out[2] = y2;
}

void Sort11(__m256d* out, const __m256d* arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d x2 = arr[2];
	__m256d y0, y1, y2, t;

	t=P(x2,11);y0=F(x1,200);t=B(t,y0,14);y0=I(x0,t);t=F(x0,214);y1=P(x2,8);t=B(t,y1,2);y1=I(x1,t);t=A(x1,t);
	y1=B(y1,t,13);t=P(x1,11);y2=P(x0,8);t=B(t,y2,2);y2=A(x2,t);y2=B(x2,y2,3);t=P(y0,9);x0=F(y1,100);t=B(t,x0,8);
	x0=I(y0,t);t=A(y0,t);x0=B(x0,t,2);t=F(y2,22);x1=F(y0,236);t=B(t,x1,2);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,2);
	t=F(y1,203);x2=A(y2,t);x2=B(y2,x2,7);t=F(x0,108);y0=F(x1,212);t=B(t,y0,4);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);
	t=F(x1,39);y1=F(x0,232);t=B(t,y1,2);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,10);t=F(x2,198);y2=I(x2,t);t=A(x2,t);
	y2=B(y2,t,4);t=F(y0,216);t=B(t,y1,9);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,4);t=F(y2,196);t=B(t,y0,9);x1=I(y1,t);
	t=A(y1,t);x1=B(x1,t,9);t=F(y1,230);x2=A(y2,t);x2=B(y2,x2,3);t=P(x0,9);t=B(t,x1,4);y0=I(x0,t);t=A(x0,t);
	y0=B(y0,t,2);t=P(x1,9);y1=F(x2,36);t=B(t,y1,8);t=B(t,x0,4);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,6);t=F(x1,231);
	y2=F(x2,216);t=B(t,y2,14);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,5);t=F(y1,132);x0=I(y0,t);x0=B(x0,y0,3);t=F(y0,246);
	x1=F(y1,108);t=B(t,x1,10);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,13);t=P(y2,9);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,2);
	t=F(x0,216);y0=F(x1,36);t=B(t,y0,8);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);t=F(x0,231);y1=F(x1,216);t=B(t,y1,6);
	y1=F(x2,36);t=B(t,y1,8);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,5);t=F(x1,231);y2=A(x2,t);y2=B(x2,y2,1);t=P(y0,6);
	x0=I(y0,t);t=A(y0,t);x0=B(x0,t,8);t=P(y1,5);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,10);x2=y2;

	out[0] = x0;
	out[1] = x1;
	out[2] = x2;
}

void Sort12(__m256d* out, const __m256d* arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d x2 = arr[2];
	__m256d y0, y1, y2, t;

	t=F(x1,236);t=B(t,x2,9);y0=I(x0,t);t=F(x2,230);y1=F(x0,100);t=B(t,y1,12);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,12);
	t=F(x1,196);t=B(t,x0,9);y2=A(x2,t);t=F(y0,198);x0=F(y1,96);t=B(t,x0,10);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,4);
	t=F(y0,237);x1=F(y2,132);t=B(t,x1,12);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,3);t=F(y1,246);x2=F(y2,108);t=B(t,x2,10);
	x2=I(y2,t);t=A(y2,t);x2=B(x2,t,13);t=P(x0,9);y0=F(x2,212);t=B(t,y0,4);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,2);
	t=F(x1,27);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,12);t=P(x2,6);y2=F(x0,232);t=B(t,y2,2);y2=I(x2,t);t=A(x2,t);
	y2=B(y2,t,10);t=F(y0,108);x0=P(y1,14);t=B(t,x0,4);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,8);t=P(y2,11);x1=P(y0,2);
	t=B(t,x1,8);t=B(t,y1,6);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,8);t=F(y2,198);x2=P(y1,8);t=B(t,x2,2);x2=I(y2,t);
	t=A(y2,t);x2=B(x2,t,6);t=P(x0,5);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,10);t=P(x1,5);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,10);
	t=P(x2,5);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,10);t=F(y0,216);x0=F(y1,100);t=B(t,x0,8);x0=I(y0,t);t=A(y0,t);
	x0=B(x0,t,4);t=F(y0,236);x1=F(y2,196);t=B(t,x1,4);t=B(t,y1,9);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,2);t=F(y1,230);
	x2=F(y2,216);t=B(t,x2,14);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,5);t=F(x1,132);y0=I(x0,t);y0=B(y0,x0,3);t=F(x0,246);
	y1=F(x2,96);t=B(t,y1,10);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,5);t=F(x1,237);y2=A(x2,t);y2=B(x2,y2,3);t=F(y0,216);
	x0=F(y1,36);t=B(t,x0,8);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,4);t=F(y0,231);x1=F(y1,216);t=B(t,x1,6);x1=F(y2,36);
	t=B(t,x1,8);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,5);t=F(y1,231);x2=F(y2,216);t=B(t,x2,14);x2=I(y2,t);t=A(y2,t);
	x2=B(x2,t,5);

	out[0] = x0;
	out[1] = x1;
	out[2] = x2;
}

void Sort13(__m256d* out, const __m256d* arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d x2 = arr[2];
	__m256d x3 = arr[3];
	__m256d y0, y1, y2, y3, t;

	t=F(x2,231);y0=F(x1,76);t=B(t,y0,14);y0=I(x0,t);t=F(x0,110);y1=A(x1,t);y1=B(x1,y1,11);t=P(x2,9);y2=F(x3,196);
	t=B(t,y2,4);y2=F(x0,36);t=B(t,y2,8);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,10);t=F(x2,230);y3=A(x3,t);y3=B(x3,y3,1);
	t=F(y0,198);x0=P(y1,2);t=B(t,x0,8);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,4);t=F(y1,108);x1=P(y0,14);t=B(t,x1,4);
	t=B(t,y3,1);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,12);t=F(y2,198);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,4);x3=A(y3,y1);
	x3=B(y3,x3,1);t=F(x0,108);y0=F(x1,212);t=B(t,y0,4);t=B(t,x2,1);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);t=P(x2,15);
	y1=F(x0,232);t=B(t,y1,2);y1=F(x3,36);t=B(t,y1,8);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,2);t=P(x1,0);t=B(t,x0,1);
	y2=A(x2,t);y2=B(x2,y2,11);t=F(x1,231);y3=A(x3,t);y3=B(x3,y3,1);t=P(y0,9);x0=F(y2,36);t=B(t,x0,12);x0=I(y0,t);
	t=A(y0,t);x0=B(x0,t,2);t=F(y1,198);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,4);t=F(y0,231);x2=F(y2,108);t=B(t,x2,10);
	x2=I(y2,t);t=A(y2,t);x2=B(x2,t,13);x3=y3;t=F(x0,108);y0=F(x1,196);t=B(t,y0,4);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);
	t=F(x0,230);y1=F(x2,72);t=B(t,y1,14);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,1);t=F(x1,222);y2=F(x3,36);t=B(t,y2,8);
	y2=I(x2,t);t=A(x2,t);y2=B(y2,t,7);t=F(x2,231);y3=A(x3,t);y3=B(x3,y3,1);t=F(y0,216);x0=F(y1,36);t=B(t,x0,8);
	x0=I(y0,t);t=A(y0,t);x0=B(x0,t,4);t=F(y0,231);x1=F(y2,144);t=B(t,x1,14);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,1);
	t=F(y1,249);x2=A(y2,t);x2=B(y2,x2,7);x3=y3;t=P(x0,6);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);t=F(x1,27);y1=I(x1,t);
	t=A(x1,t);y1=B(y1,t,12);t=F(x2,27);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,12);y3=x3;x0=y0;t=P(y1,5);x1=I(y1,t);
	t=A(y1,t);x1=B(x1,t,10);t=P(y2,5);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,10);x3=y3;t=F(x1,36);y0=I(x0,t);y0=B(y0,x0,7);
	t=F(x0,231);y1=F(x1,216);t=B(t,y1,6);y1=F(x2,36);t=B(t,y1,8);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,5);t=F(x1,231);
	y2=F(x2,216);t=B(t,y2,14);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,5);y3=x3;

	out[0] = y0;
	out[1] = y1;
	out[2] = y2;
	out[3] = y3;
}

void Sort14(__m256d* out, const __m256d* arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d x2 = arr[2];
	__m256d x3 = arr[3];
	__m256d y0, y1, y2, y3, t;

	t=P(x0,5);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,10);t=P(x1,5);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,10);t=P(x2,5);
	y2=I(x2,t);t=A(x2,t);y2=B(y2,t,10);t=P(x3,9);y3=I(x3,t);t=A(x3,t);y3=B(y3,t,2);t=F(y0,78);x0=I(y0,t);
	t=A(y0,t);x0=B(x0,t,12);x1=I(y1,y2);x1=B(x1,y1,12);t=F(y3,68);t=B(t,y1,3);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,3);
	t=F(y2,238);x3=A(y3,t);x3=B(y3,x3,3);t=F(x2,246);y0=F(x1,232);t=B(t,y0,2);y0=F(x3,100);t=B(t,y0,8);y0=I(x0,t);
	t=P(x2,8);y1=F(x0,212);t=B(t,y1,4);y1=F(x3,36);t=B(t,y1,8);t=B(t,x1,1);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,4);
	t=P(x1,11);y2=F(x0,132);t=B(t,y2,12);y2=A(x2,t);y2=B(x2,y2,13);t=F(x1,231);y3=F(x0,236);t=B(t,y3,2);
	y3=A(x3,t);y3=B(x3,y3,3);t=P(y1,0);x0=F(y2,196);t=B(t,x0,4);x0=I(y0,t);x0=B(x0,y0,1);t=P(y0,15);x1=F(y2,172);
	t=B(t,x1,10);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,5);t=F(y0,230);x2=P(y3,8);t=B(t,x2,2);x2=F(y1,116);t=B(t,x2,12);
	x2=I(y2,t);t=A(y2,t);x2=B(x2,t,13);t=P(y2,11);x3=A(y3,t);x3=B(y3,x3,1);t=P(x0,9);y0=F(x2,100);t=B(t,y0,8);
	y0=I(x0,t);t=A(x0,t);y0=B(y0,t,2);t=F(x2,198);y1=F(x1,108);t=B(t,y1,10);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,8);
	t=F(x1,198);y2=F(x0,236);t=B(t,y2,2);y2=A(x2,t);y2=B(x2,y2,7);t=P(x3,9);y3=I(x3,t);t=A(x3,t);y3=B(y3,t,2);
	t=F(y1,196);x0=I(y0,t);x0=B(x0,y0,1);t=F(y0,230);t=B(t,y2,4);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,11);t=F(y2,108);
	t=B(t,y3,1);t=B(t,y1,4);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,12);x3=A(y3,y2);x3=B(y3,x3,1);t=F(x0,216);y0=F(x1,100);
	t=B(t,y0,8);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);t=F(x1,198);y1=F(x0,236);t=B(t,y1,2);y1=F(x2,100);t=B(t,y1,8);
	y1=I(x1,t);t=A(x1,t);y1=B(y1,t,6);t=F(x2,198);y2=F(x1,236);t=B(t,y2,2);y2=F(x3,36);t=B(t,y2,8);y2=I(x2,t);
	t=A(x2,t);y2=B(y2,t,6);t=F(x2,231);y3=A(x3,t);y3=B(x3,y3,1);t=P(y0,6);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,8);
	t=P(y1,5);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,10);t=P(y2,5);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,10);x3=y3;t=F(x1,36);
	y0=I(x0,t);y0=B(y0,x0,7);t=F(x0,231);y1=F(x1,216);t=B(t,y1,6);y1=F(x2,36);t=B(t,y1,8);y1=I(x1,t);t=A(x1,t);
	y1=B(y1,t,5);t=F(x1,231);y2=F(x2,216);t=B(t,y2,14);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,5);y3=x3;

	out[0] = y0;
	out[1] = y1;
	out[2] = y2;
	out[3] = y3;
}

void Sort15(__m256d* out, const __m256d* arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d x2 = arr[2];
	__m256d x3 = arr[3];
	__m256d y0, y1, y2, y3, t;

	t=F(x1,230);y0=F(x2,104);t=B(t,y0,10);t=B(t,x3,4);y0=I(x0,t);t=F(x0,196);t=B(t,x3,3);t=B(t,x2,8);y1=I(x1,t);
	t=A(x1,t);y1=B(y1,t,4);t=F(x0,220);t=B(t,x1,8);y2=A(x2,t);y2=B(x2,y2,14);t=B(t,x1,3);t=B(t,x0,4);y3=A(x3,t);
	y3=B(x3,y3,7);t=F(y1,23);x0=I(y0,t);x0=B(x0,y0,2);t=F(y0,43);x1=P(y2,14);t=B(t,x1,4);x1=I(y1,t);t=A(y1,t);
	x1=B(x1,t,11);t=F(y2,198);x2=P(y3,8);t=B(t,x2,2);x2=P(y1,2);t=B(t,x2,8);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,12);
	t=P(y2,11);x3=F(y3,216);t=B(t,x3,14);x3=I(y3,t);t=A(y3,t);x3=B(x3,t,5);t=P(x0,6);t=B(t,x3,2);y0=I(x0,t);
	t=A(x0,t);y0=B(y0,t,8);t=F(x1,198);y1=F(x2,36);t=B(t,y1,10);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,4);t=F(x1,231);
	y2=F(x3,36);t=B(t,y2,12);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,3);t=F(x2,231);t=B(t,x0,2);y3=A(x3,t);y3=B(x3,y3,7);
	t=F(y0,39);x0=P(y1,8);t=B(t,x0,2);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,8);t=P(y0,11);x1=F(y1,108);t=B(t,x1,10);
	x1=F(y3,212);t=B(t,x1,4);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,9);t=P(y2,5);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,10);
	t=F(y3,198);x3=F(y1,232);t=B(t,x3,2);x3=I(y3,t);t=A(y3,t);x3=B(x3,t,6);t=F(x0,198);y0=F(x2,36);t=B(t,y0,8);
	t=B(t,x1,2);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);t=F(x1,198);y1=P(x2,2);t=B(t,y1,8);t=B(t,x0,2);y1=I(x1,t);
	t=A(x1,t);y1=B(y1,t,6);t=F(x0,231);y2=F(x2,108);t=B(t,y2,10);y2=P(x1,14);t=B(t,y2,4);y2=I(x2,t);t=A(x2,t);
	y2=B(y2,t,13);t=P(x3,9);y3=I(x3,t);t=A(x3,t);y3=B(y3,t,2);t=P(y0,9);x0=F(y1,212);t=B(t,x0,4);x0=P(y2,2);
	t=B(t,x0,8);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,2);t=F(y0,232);x1=P(y1,6);t=B(t,x1,12);t=B(t,y2,1);x1=I(y1,t);
	t=A(y1,t);x1=B(x1,t,10);t=F(y3,96);x2=P(y0,14);t=B(t,x2,4);t=B(t,y1,1);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,5);
	t=F(y2,237);x3=A(y3,t);x3=B(y3,x3,3);t=F(x0,216);y0=F(x1,36);t=B(t,y0,8);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);
	t=F(x0,231);y1=F(x1,216);t=B(t,y1,6);y1=F(x2,100);t=B(t,y1,8);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,5);t=F(x2,198);
	y2=F(x1,236);t=B(t,y2,2);y2=F(x3,36);t=B(t,y2,8);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,6);t=F(x2,231);y3=A(x3,t);
	y3=B(x3,y3,1);t=F(y1,100);x0=I(y0,t);x0=B(x0,y0,7);t=F(y1,198);x1=F(y0,236);t=B(t,x1,2);x1=F(y2,36);
	t=B(t,x1,8);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,6);t=F(y1,231);x2=F(y2,216);t=B(t,x2,14);x2=I(y2,t);t=A(y2,t);
	x2=B(x2,t,5);x3=y3;t=P(x0,6);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);t=P(x1,5);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,10);
	t=P(x2,5);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,10);y3=x3;

	out[0] = y0;
	out[1] = y1;
	out[2] = y2;
	out[3] = y3;
}

void Sort16(__m256d* out, const __m256d* arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d x2 = arr[2];
	__m256d x3 = arr[3];
	__m256d y0, y1, y2, y3, t;

	t=P(x1,9);y0=F(x3,68);t=B(t,y0,12);y0=I(x0,t);t=P(x0,9);y1=P(x1,6);t=B(t,y1,12);y1=I(x1,t);t=A(x1,t);
	y1=B(y1,t,11);t=P(x2,9);y2=P(x3,6);t=B(t,y2,12);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,2);t=F(x0,238);y3=P(x2,6);
	t=B(t,y3,12);y3=A(x3,t);t=F(y0,198);x0=F(y2,232);t=B(t,x0,2);x0=P(y1,2);t=B(t,x0,8);x0=I(y0,t);t=A(y0,t);
	x0=B(x0,t,4);t=F(y1,39);x1=F(y3,232);t=B(t,x1,2);x1=P(y0,14);t=B(t,x1,4);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,12);
	t=F(y2,39);x2=P(y3,8);t=B(t,x2,2);x2=F(y0,212);t=B(t,x2,4);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,12);t=P(y2,11);
	x3=F(y3,108);t=B(t,x3,10);x3=F(y1,212);t=B(t,x3,4);x3=I(y3,t);t=A(y3,t);x3=B(x3,t,13);t=P(x2,14);y0=F(x0,108);
	t=B(t,y0,10);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);t=P(x3,11);t=B(t,x2,6);y1=I(x1,t);t=P(x0,2);t=B(t,x1,6);
	y2=A(x2,t);t=F(x3,198);y3=P(x1,8);t=B(t,y3,10);y3=I(x3,t);t=A(x3,t);y3=B(y3,t,14);t=P(y0,9);x0=F(y1,196);
	t=B(t,x0,4);x0=F(y2,36);t=B(t,x0,8);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,2);t=F(y0,230);x1=F(y1,216);t=B(t,x1,6);
	x1=F(y3,36);t=B(t,x1,8);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,5);t=F(y0,231);x2=F(y2,216);t=B(t,x2,6);x2=F(y3,100);
	t=B(t,x2,8);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,5);t=F(y1,231);x3=F(y2,236);t=B(t,x3,2);x3=P(y3,6);t=B(t,x3,12);
	x3=I(y3,t);t=A(y3,t);x3=B(x3,t,11);t=F(x0,108);y0=F(x1,212);t=B(t,y0,4);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);
	t=F(x2,212);y1=F(x0,232);t=B(t,y1,2);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,2);t=F(x1,232);y2=F(x3,212);t=B(t,y2,4);
	y2=I(x2,t);t=A(x2,t);y2=B(y2,t,11);t=F(x3,198);y3=F(x2,232);t=B(t,y3,2);y3=I(x3,t);t=A(x3,t);y3=B(y3,t,6);
	t=F(y0,216);x0=F(y1,100);t=B(t,x0,8);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,4);t=F(y2,71);x1=F(y0,236);t=B(t,x1,2);
	x1=I(y1,t);t=A(y1,t);x1=B(x1,t,2);t=F(y1,46);x2=F(y3,196);t=B(t,x2,4);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,11);
	t=F(y2,230);x3=F(y3,216);t=B(t,x3,14);x3=I(y3,t);t=A(y3,t);x3=B(x3,t,5);t=P(x0,6);y0=I(x0,t);t=A(x0,t);
	y0=B(y0,t,8);t=P(x1,5);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,10);t=P(x2,5);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,10);
	t=P(x3,9);y3=I(x3,t);t=A(x3,t);y3=B(y3,t,2);x0=y0;t=F(y1,78);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,12);t=F(y2,78);
	x2=I(y2,t);t=A(y2,t);x2=B(x2,t,12);x3=y3;t=F(x1,36);y0=I(x0,t);y0=B(y0,x0,7);t=F(x0,231);y1=F(x1,216);
	t=B(t,y1,6);y1=F(x2,36);t=B(t,y1,8);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,5);t=F(x1,231);y2=F(x2,216);t=B(t,y2,6);
	y2=F(x3,36);t=B(t,y2,8);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,5);t=F(x2,231);y3=A(x3,t);y3=B(x3,y3,1);

	out[0] = y0;
	out[1] = y1;
	out[2] = y2;
	out[3] = y3;
}

__m256d Sort2(__m256d x0)
{
	__m256d y0, t;

	t=P(x0,9);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,2);

	return y0;
}

__m256d Sort3(__m256d x0)
{
	__m256d y0, t;

	t=F(x0,198);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);t=P(y0,9);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,2);t=F(x0,216);
	y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);

	return y0;
}

__m256d Sort4(__m256d x0)
{
	__m256d y0, t;

	t=F(x0,78);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,12);t=P(y0,5);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,10);t=F(x0,216);
	y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);

	return y0;
}

} // End namespace hotia