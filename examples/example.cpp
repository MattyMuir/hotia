#include <iostream>
#include <format>

#include "hotia.h"

int main()
{
	hotia::Interval a = { 1, 2 };
	hotia::Interval b = { -5, 7 };
	hotia::Interval c = a * b;

	std::cout << std::format("{}", c);
}