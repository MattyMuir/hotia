#pragma once
#include <hotia.h>

void DoNotOptimize(const hotia::Interval&) __attribute__((noinline));