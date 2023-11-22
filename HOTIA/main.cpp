#include <print>

#include "hotia.h"

#include "Timer.h"

int main()
{
	hotia::Interval a{ 1.0, 2.0 };
	hotia::Interval b{ 3.0, 4.0 };

	hotia::Interval c = a + b;

	std::println("{}", c);
}