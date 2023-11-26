#include <print>

#include "hotia.h"

int main()
{
	hotia::Interval a{ { { 1, 2 }, { 3, 4 }, { 5, 6 }, { 7, 8 } } };
	hotia::Interval b{ { { 1, 2 }, { 3, 4 }, { 5, 6 }, { 107, 108 } } };

	hotia::Interval c = a - b;

	std::println("{}", c);
}