#include <iostream>
#include <array>
#include <format>
#include <unordered_map>
#include <fstream>

#include <hotia.h>

#include "nooptimize.h"

#define BENCH(f, ...) { std::cout << "Benchmarking " #f "...\n"; timings[#f] = Bench<hotia::f>(__VA_ARGS__); }

using UnaryBenchData = std::array<double, 4>;
using BinaryBenchData = std::array<double, 16>;
using UnaryFunc = hotia::Interval(*)(const hotia::Interval&);
using BinaryFunc = hotia::Interval(*)(const hotia::Interval&, const hotia::Interval&);

// === Parameters ===
static constexpr size_t NumData = 1'000;
static constexpr size_t NumIter = 1'000;
// ==================

template <UnaryFunc Func>
double BenchSingle(size_t intNum, std::pair<double, double> domain)
{
	std::uniform_real_distribution<double> dist{ domain.first, domain.second };

	// Prepare data
	std::vector<hotia::Interval> data;
	for (size_t i = 0; i < NumData; i++)
		data.push_back(hotia::Random(intNum, dist, true));

	Timer t;
	hotia::Interval _ = 0.0;
	for (size_t i = 0; i < NumIter; i++)
		for (const hotia::Interval& x : data)
			DoNotOptimize(Func(x));
	t.Stop();

	return t.GetSeconds();
}

template <UnaryFunc Func>
UnaryBenchData Bench(std::pair<double, double> domain = { -10.0, 10.0 })
{
	UnaryBenchData ret;
	for (size_t intNum = 1; intNum <= 4; intNum++)
		ret[intNum - 1] = BenchSingle<Func>(intNum, domain);
	return ret;
}

int main()
{
	std::unordered_map<std::string, UnaryBenchData> timings;
	BENCH(minus);
	BENCH(exp);
	BENCH(sqrt);
	BENCH(log);
	BENCH(abs);
	BENCH(factorial);
	BENCH(gamma);
	BENCH(erf);
	BENCH(erfc);
	BENCH(floor);
	BENCH(ceil);
	BENCH(round);
	BENCH(trunc);
	BENCH(sign);
	BENCH(sin);
	BENCH(cos);
	BENCH(tan);
	BENCH(asin);
	BENCH(acos);
	BENCH(atan);
	BENCH(sinh);
	BENCH(cosh);
	BENCH(tanh);
	BENCH(asinh);
	BENCH(acosh);
	BENCH(atanh);

	std::ofstream file{ "bench.csv" };
	for (const auto& [func, times] : timings)
	{
		file << func;
		for (double t : times) file << ", " << t;
		file << '\n';
	}
}