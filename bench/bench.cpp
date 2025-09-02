#include <iostream>
#include <array>
#include <format>
#include <unordered_map>
#include <fstream>

#include <hotia.h>

#include "nooptimize.h"

#define BENCH1(f, ...) { std::cout << "Benchmarking " #f "...\n"; unaryTimings[#f] = Bench1<hotia::f>(__VA_ARGS__); }
#define BENCH2(f, ...) { std::cout << "Benchmarking " #f "...\n"; binaryTimings[#f] = Bench2<hotia::f>(__VA_ARGS__); }

using UnaryBenchData = std::array<double, 4>;
using BinaryBenchData = std::array<double, 16>;
using UnaryFunc = hotia::Interval(*)(const hotia::Interval&);
using BinaryFunc = hotia::Interval(*)(const hotia::Interval&, const hotia::Interval&);

// === Parameters ===
static constexpr size_t NumData = 2'000;
static constexpr size_t NumIter = 2'000;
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
	for (size_t i = 0; i < NumIter; i++)
		for (const hotia::Interval& x : data)
			DoNotOptimize(Func(x));
	t.Stop();

	return t.GetSeconds();
}

template <BinaryFunc Func>
double BenchSingle(size_t aNum, size_t bNum, std::pair<double, double> domain)
{
	std::uniform_real_distribution<double> dist{ domain.first, domain.second };

	// Prepare data
	std::vector<hotia::Interval> as, bs;
	for (size_t i = 0; i < NumData; i++)
	{
		as.push_back(hotia::Random(aNum, dist, true));
		bs.push_back(hotia::Random(bNum, dist, true));
	}

	Timer t;
	for (size_t i = 0; i < NumIter; i++)
		for (size_t di = 0; di < NumData; di++)
			DoNotOptimize(Func(as[di], bs[di]));
	t.Stop();

	return t.GetSeconds();
}

template <UnaryFunc Func>
UnaryBenchData Bench1(std::pair<double, double> domain = { -10.0, 10.0 })
{
	UnaryBenchData ret;
	for (size_t intNum = 1; intNum <= 4; intNum++)
		ret[intNum - 1] = BenchSingle<Func>(intNum, domain);
	return ret;
}

template <BinaryFunc Func>
BinaryBenchData Bench2(std::pair<double, double> domain = { -10.0, 10.0 })
{
	BinaryBenchData ret;
	for (size_t bNum = 1; bNum <= 4; bNum++)
		for (size_t aNum = 1; aNum <= 4; aNum++)
			ret[(bNum - 1) * 4 + (aNum - 1)] = BenchSingle<Func>(aNum, bNum, domain);
	return ret;
}

void Test1()
{
	std::uniform_real_distribution<double> dist{ -10, 10 };

	// Prepare data
	std::vector<hotia::Interval> data;
	for (size_t i = 0; i < NumData; i++)
		data.push_back(hotia::Random(1, dist, true));

	Timer t;
	for (size_t i = 0; i < NumIter; i++)
		for (const hotia::Interval& x : data)
			DoNotOptimize(hotia::Reciprocal(x));
	t.Stop();

	std::cout << t.GetSeconds() << '\n';
}

void Test2()
{
	std::uniform_real_distribution<double> dist{ -10, 10 };

	// Prepare data
	std::vector<hotia::Interval> data;
	for (size_t i = 0; i < NumData; i++)
		data.push_back(hotia::Random(4, dist, true));

	Timer t;
	for (size_t i = 0; i < NumIter; i++)
		for (const hotia::Interval& x : data)
			DoNotOptimize(hotia::Reciprocal(x));
	t.Stop();

	std::cout << t.GetSeconds() << '\n';
}

int main()
{
	/*
	std::unordered_map<std::string, UnaryBenchData> unaryTimings;
	std::unordered_map<std::string, BinaryBenchData> binaryTimings;
	BENCH1(minus);
	BENCH1(exp);
	BENCH1(sqrt);
	BENCH1(log);
	BENCH1(abs);
	BENCH1(factorial);
	BENCH1(gamma);
	BENCH1(erf);
	BENCH1(erfc);
	BENCH1(floor);
	BENCH1(ceil);
	BENCH1(round);
	BENCH1(trunc);
	BENCH1(sign);
	BENCH1(sin);
	BENCH1(cos);
	BENCH1(tan);
	BENCH1(asin);
	BENCH1(acos);
	BENCH1(atan);
	BENCH1(sinh);
	BENCH1(cosh);
	BENCH1(tanh);
	BENCH1(asinh);
	BENCH1(acosh);
	BENCH1(atanh);
	BENCH1(Reciprocal);

	BENCH2(add);
	BENCH2(sub);
	BENCH2(mul);
	BENCH2(div);
	BENCH2(pow);
	BENCH2(log);
	BENCH2(min);
	BENCH2(max);
	BENCH2(gcd);

	std::cout << "Saving unary results\n";
	std::ofstream unaryFile{ "unaries.csv" };
	for (const auto& [func, times] : unaryTimings)
	{
		unaryFile << func;
		for (double t : times) unaryFile << ", " << t;
		unaryFile << '\n';
	}

	std::cout << "Saving binary results\n";
	std::ofstream binaryFile{ "binaries.csv" };
	for (const auto& [func, times] : binaryTimings)
	{
		binaryFile << func;
		for (double t : times) binaryFile << ", " << t;
		binaryFile << '\n';
	}
	*/

	std::unordered_map<std::string, BinaryBenchData> binaryTimings;
	BENCH2(log);
}