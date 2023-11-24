#include "simdsort.h"

#define B _mm256_blend_pd
#define I _mm256_min_pd
#define F _mm256_permute4x64_pd
#define A _mm256_max_pd
#define P _mm256_permute_pd

namespace hotia
{

std::array<__m256d, 4> SimdSort(const std::array<__m256d, 4>& arr, size_t num)
{
	switch (num)
	{
	case 1: return arr;
	case 2: return Sort2(arr);
	case 3: return Sort3(arr);
	case 4: return Sort4(arr);
	case 6: return Sort6(arr);
	case 8: return Sort8(arr);
	case 9: return Sort9(arr);
	case 12: return Sort12(arr);
	case 16: return Sort16(arr);
	default: std::unreachable();
	}
}

std::array<__m256d, 4> Sort2(const std::array<__m256d, 4>& arr)
{
	__m256d x0 = arr[0];
	__m256d y0, t;

	t=P(x0,9);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,2);

	return { y0 };
}

std::array<__m256d, 4> Sort3(const std::array<__m256d, 4>& arr)
{
	__m256d x0 = arr[0];
	__m256d y0, t;

	t=F(x0,198);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);t=P(y0,9);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,2);t=F(x0,216);
	y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);

	return { y0 };
}

std::array<__m256d, 4> Sort4(const std::array<__m256d, 4>& arr)
{
	__m256d x0 = arr[0];
	__m256d y0, t;

	t=F(x0,78);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,12);t=P(y0,5);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,10);t=F(x0,216);
	y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);

	return { y0 };
}

std::array<__m256d, 4> Sort6(const std::array<__m256d, 4>& arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d y0, y1, t, T;

	t=F(x1,197);T=F(x0,108);t=B(t,T,10);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);t=F(x0,226);t=B(t,x1,12);y1=A(x1,t);
	y1=B(x1,y1,3);t=F(y0,216);T=F(y1,36);t=B(t,T,8);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,4);t=F(y0,231);t=B(t,y1,14);
	x1=A(y1,t);x1=B(y1,x1,1);t=F(x0,39);T=F(x1,212);t=B(t,T,4);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);t=F(x0,232);
	t=B(t,x1,13);y1=A(x1,t);y1=B(x1,y1,2);t=P(y0,5);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,10);t=P(y1,9);x1=I(y1,t);
	t=A(y1,t);x1=B(x1,t,2);t=F(x0,216);T=F(x1,36);t=B(t,T,8);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);t=F(x0,231);
	t=B(t,x1,14);y1=A(x1,t);y1=B(x1,y1,1);

	return { y0, y1 };
}

std::array<__m256d, 4> Sort8(const std::array<__m256d, 4>& arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d y0, y1, t, T;

	t=F(x0,78);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,12);t=F(x1,78);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,12);x0=I(y0,y1);
	x1=A(y1,y0);t=P(x0,5);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,10);t=P(x1,5);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,10);
	t=F(y1,68);t=B(t,y0,3);x0=I(y0,t);x0=B(x0,y0,3);t=F(y0,238);t=B(t,y1,12);x1=A(y1,t);x1=B(y1,x1,3);t=P(x1,0);
	t=B(t,x0,5);y0=I(x0,t);y0=B(y0,x0,5);t=P(x0,15);t=B(t,x1,10);y1=A(x1,t);y1=B(x1,y1,5);t=F(y0,216);T=F(y1,36);
	t=B(t,T,8);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,4);t=F(y0,231);T=F(y1,216);t=B(t,T,14);x1=I(y1,t);t=A(y1,t);
	x1=B(x1,t,5);

	return { x0, x1 };
}

std::array<__m256d, 4> Sort9(const std::array<__m256d, 4>& arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d x2 = arr[2];
	__m256d y0, y1, y2, t, T;

	t=F(x0,39);T=F(x1,220);t=B(t,T,6);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);t=F(x0,104);t=B(t,x2,1);t=B(t,x1,4);
	y1=I(x1,t);t=A(x1,t);y1=B(y1,t,10);t=B(t,x1,1);t=B(t,x2,14);y2=A(x2,t);y2=B(x2,y2,1);t=F(y1,199);T=F(y2,36);
	t=B(t,T,8);t=B(t,y0,2);x0=I(y0,t);x0=B(x0,y0,2);t=F(y0,38);T=F(y1,216);t=B(t,T,6);x1=I(y1,t);t=A(y1,t);
	x1=B(x1,t,13);t=F(y0,231);t=B(t,y2,14);x2=A(y2,t);x2=B(y2,x2,1);t=F(x0,78);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,12);
	t=P(x1,9);T=F(x2,36);t=B(t,T,8);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,2);t=F(x1,231);t=B(t,x2,14);y2=A(x2,t);
	y2=B(x2,y2,1);t=P(y1,0);t=B(t,y0,5);x0=I(y0,t);x0=B(x0,y0,5);t=P(y0,15);T=F(y1,108);t=B(t,T,10);x1=I(y1,t);
	t=A(y1,t);x1=B(x1,t,13);x2=y2;t=P(x0,9);T=F(x1,68);t=B(t,T,12);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,2);t=F(x0,238);
	T=F(x2,196);t=B(t,T,4);t=B(t,x1,8);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,3);t=F(x1,230);t=B(t,x2,14);y2=A(x2,t);
	y2=B(x2,y2,1);t=P(y0,6);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,8);t=P(y1,5);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,10);
	x2=y2;t=F(x0,216);T=F(x1,36);t=B(t,T,8);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,4);t=F(x0,231);T=F(x1,216);t=B(t,T,14);
	y1=I(x1,t);t=A(x1,t);y1=B(y1,t,5);y2=x2;

	return { y0, y1, y2 };
}

std::array<__m256d, 4> Sort12(const std::array<__m256d, 4>& arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d x2 = arr[2];
	__m256d y0, y1, y2, t, T;

	t=F(x1,236);t=B(t,x2,9);y0=I(x0,t);t=F(x2,230);T=F(x0,100);t=B(t,T,12);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,12);
	t=F(x1,196);t=B(t,x0,9);y2=A(x2,t);t=F(y0,198);T=F(y1,96);t=B(t,T,10);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,4);
	t=F(y0,237);T=F(y2,132);t=B(t,T,12);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,3);t=F(y1,246);T=F(y2,108);t=B(t,T,10);
	x2=I(y2,t);t=A(y2,t);x2=B(x2,t,13);t=P(x0,9);T=F(x2,212);t=B(t,T,4);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,2);
	t=F(x1,27);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,12);t=P(x2,6);T=F(x0,232);t=B(t,T,2);y2=I(x2,t);t=A(x2,t);
	y2=B(y2,t,10);t=F(y0,108);T=P(y1,14);t=B(t,T,4);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,8);t=P(y2,11);T=P(y0,2);
	t=B(t,T,8);t=B(t,y1,6);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,8);t=F(y2,198);T=P(y1,8);t=B(t,T,2);x2=I(y2,t);
	t=A(y2,t);x2=B(x2,t,6);t=P(x0,5);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,10);t=P(x1,5);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,10);
	t=P(x2,5);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,10);t=F(y0,216);T=F(y1,100);t=B(t,T,8);x0=I(y0,t);t=A(y0,t);
	x0=B(x0,t,4);t=F(y0,236);T=F(y2,196);t=B(t,T,4);t=B(t,y1,9);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,2);t=F(y1,230);
	T=F(y2,216);t=B(t,T,14);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,5);t=F(x1,132);t=B(t,x0,3);y0=I(x0,t);y0=B(y0,x0,3);
	t=F(x0,246);T=F(x2,96);t=B(t,T,10);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,5);t=F(x1,237);t=B(t,x2,12);y2=A(x2,t);
	y2=B(x2,y2,3);t=F(y0,216);T=F(y1,36);t=B(t,T,8);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,4);t=F(y0,231);T=F(y1,216);
	t=B(t,T,6);T=F(y2,36);t=B(t,T,8);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,5);t=F(y1,231);T=F(y2,216);t=B(t,T,14);
	x2=I(y2,t);t=A(y2,t);x2=B(x2,t,5);

	return { x0, x1, x2 };
}

std::array<__m256d, 4> Sort16(const std::array<__m256d, 4>& arr)
{
	__m256d x0 = arr[0];
	__m256d x1 = arr[1];
	__m256d x2 = arr[2];
	__m256d x3 = arr[3];
	__m256d y0, y1, y2, y3, t, T;

	t=P(x1,9);T=F(x3,68);t=B(t,T,12);y0=I(x0,t);t=P(x0,9);T=P(x1,6);t=B(t,T,12);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,11);
	t=P(x2,9);T=P(x3,6);t=B(t,T,12);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,2);t=F(x0,238);T=P(x2,6);t=B(t,T,12);
	y3=A(x3,t);t=F(y0,198);T=F(y2,232);t=B(t,T,2);T=P(y1,2);t=B(t,T,8);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,4);
	t=F(y1,39);T=F(y3,232);t=B(t,T,2);T=P(y0,14);t=B(t,T,4);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,12);t=F(y2,39);
	T=P(y3,8);t=B(t,T,2);T=F(y0,212);t=B(t,T,4);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,12);t=P(y2,11);T=F(y3,108);
	t=B(t,T,10);T=F(y1,212);t=B(t,T,4);x3=I(y3,t);t=A(y3,t);x3=B(x3,t,13);t=P(x2,14);T=F(x0,108);t=B(t,T,10);
	y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);t=P(x3,11);t=B(t,x2,6);y1=I(x1,t);t=P(x0,2);t=B(t,x1,6);y2=A(x2,t);
	t=F(x3,198);T=P(x1,8);t=B(t,T,10);y3=I(x3,t);t=A(x3,t);y3=B(y3,t,14);t=P(y0,9);T=F(y1,196);t=B(t,T,4);
	T=F(y2,36);t=B(t,T,8);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,2);t=F(y0,230);T=F(y1,216);t=B(t,T,6);T=F(y3,36);
	t=B(t,T,8);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,5);t=F(y0,231);T=F(y2,216);t=B(t,T,6);T=F(y3,100);t=B(t,T,8);
	x2=I(y2,t);t=A(y2,t);x2=B(x2,t,5);t=F(y1,231);T=F(y2,236);t=B(t,T,2);T=P(y3,6);t=B(t,T,12);x3=I(y3,t);
	t=A(y3,t);x3=B(x3,t,11);t=F(x0,108);T=F(x1,212);t=B(t,T,4);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);t=F(x2,212);
	T=F(x0,232);t=B(t,T,2);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,2);t=F(x1,232);T=F(x3,212);t=B(t,T,4);y2=I(x2,t);
	t=A(x2,t);y2=B(y2,t,11);t=F(x3,198);T=F(x2,232);t=B(t,T,2);y3=I(x3,t);t=A(x3,t);y3=B(y3,t,6);t=F(y0,216);
	T=F(y1,100);t=B(t,T,8);x0=I(y0,t);t=A(y0,t);x0=B(x0,t,4);t=F(y2,71);T=F(y0,236);t=B(t,T,2);x1=I(y1,t);
	t=A(y1,t);x1=B(x1,t,2);t=F(y1,46);T=F(y3,196);t=B(t,T,4);x2=I(y2,t);t=A(y2,t);x2=B(x2,t,11);t=F(y2,230);
	T=F(y3,216);t=B(t,T,14);x3=I(y3,t);t=A(y3,t);x3=B(x3,t,5);t=P(x0,6);y0=I(x0,t);t=A(x0,t);y0=B(y0,t,8);
	t=P(x1,5);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,10);t=P(x2,5);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,10);t=P(x3,9);
	y3=I(x3,t);t=A(x3,t);y3=B(y3,t,2);x0=y0;t=F(y1,78);x1=I(y1,t);t=A(y1,t);x1=B(x1,t,12);t=F(y2,78);x2=I(y2,t);
	t=A(y2,t);x2=B(x2,t,12);x3=y3;t=F(x1,36);t=B(t,x0,7);y0=I(x0,t);y0=B(y0,x0,7);t=F(x0,231);T=F(x1,216);
	t=B(t,T,6);T=F(x2,36);t=B(t,T,8);y1=I(x1,t);t=A(x1,t);y1=B(y1,t,5);t=F(x1,231);T=F(x2,216);t=B(t,T,6);
	T=F(x3,36);t=B(t,T,8);y2=I(x2,t);t=A(x2,t);y2=B(y2,t,5);t=F(x2,231);t=B(t,x3,14);y3=A(x3,t);y3=B(x3,y3,1);

	return { y0, y1, y2, y3 };
}

} // End namespace hotia