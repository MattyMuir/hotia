#include <iostream>
#include <format>

#include "hotia.h"

int main()
{
	hotia::Interval a = { -1, 2 };
	hotia::Interval b = { 3, 5 };
	hotia::Interval c = a * b;

	std::cout << std::format("{}\n", c);
}