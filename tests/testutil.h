#pragma once
#include <iostream>
#include <charconv>

#include <hotia.h>

#define ERROR(msg) { std::cout << msg << '\n'; return 1; }

static int GetTestIndex(size_t& testIdx, int argc, char** argv)
{
	// Check number of arguments is correct
	if (argc != 2)
		ERROR("Test must have exactly one extra argument");

	// Get second argument
	std::string arg{ argv[1] };

	// Convert to integer
	auto convRes = std::from_chars(arg.data(), arg.data() + arg.size(), testIdx);
	if (convRes.ec != std::errc())
		ERROR("Test index could not be parsed");

	return 0;
}