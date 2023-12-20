#include <iostream>
#include <format>

#include "hotia.h"

int main()
{
	hotia::Interval a = 5;
	hotia::Interval b = 10;
	hotia::Interval c = a * b;

	std::cout << std::format("{}", c);
}