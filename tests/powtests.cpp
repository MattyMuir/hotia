#include <string>
#include <vector>
#include <charconv>
#include <random>
#include <limits>

#include <hotia.h>

#define ERROR(msg) { std::cout << msg << '\n'; return 1; }

template <typename T>
T ChooseRandom(const std::vector<T>& arr)
{
	static std::mt19937_64 gen{ std::random_device{}() };
	std::uniform_int_distribution<size_t> idx{ 0, arr.size() - 1 };

	return arr[idx(gen)];
}

double RandomBetween(double inf, double sup, const std::vector<double>& special)
{
	static std::mt19937_64 gen{ std::random_device{}() };
	static std::uniform_real_distribution<float> chance{ 0.0f, 1.0f };
	std::uniform_real_distribution<double> dist{ inf, sup };

	// Filter special values
	static std::vector<size_t> specialIdx;
	specialIdx.clear();
	for (size_t i = 0; i < special.size(); i++)
		if (inf < special[i] && special[i] < sup) specialIdx.push_back(i);

	float c = chance(gen);
	if (c < 0.1f) return (gen() & 1) ? inf : sup; // Return an endpoint 10% of the time
	if (c < 0.2f && !specialIdx.empty()) return special[ChooseRandom(specialIdx)]; // Return special value another 10% of the time
	
	return dist(gen);
}

double RandomIntBetween(double inf, double sup)
{
	static std::mt19937_64 gen{ std::random_device{}() };
	std::uniform_real_distribution<double> dist{ inf, sup };
	return std::round(dist(gen));
}

std::pair<double, double> RandomInterval(const std::vector<double>& special, std::uniform_real_distribution<double> dist)
{
	static std::mt19937_64 gen{ std::random_device{}() };
	static std::uniform_real_distribution<float> chance{ 0.0f, 1.0f };

	// Generate endpoints
	double v1 = (chance(gen) < 0.2f) ? ChooseRandom(special) : dist(gen);
	double v2 = (chance(gen) < 0.2f) ? ChooseRandom(special) : dist(gen);

	return { std::min(v1, v2), std::max(v1, v2) };
}

double MyPow(double x, double y)
{
	if (x == 0 && y <= 0) return std::numeric_limits<double>::quiet_NaN();

	return std::pow(x, y);
}

int SampleTest()
{
	// === Parameters ===
	static constexpr size_t NumIntervals = 100'000;
	static constexpr size_t NumSamples = 100;
	std::uniform_real_distribution<double> xDist{ -10, 10 };
	std::uniform_real_distribution<double> yDist{ -10, 10 };
	std::vector<double> specialX{ -1, 0, 1 };
	std::vector<double> specialY{ -1, 0, 1, 2 };
	// ==================

	for (size_t intIdx = 0; intIdx < NumIntervals; intIdx++)
	{
		auto [xInf, xSup] = RandomInterval(specialX, xDist);
		auto [yInf, ySup] = RandomInterval(specialY, yDist);

		double yInfRound = std::ceil(yInf);
		double ySupRound = std::floor(ySup);

		const hotia::Interval xi{ xInf, xSup };
		const hotia::Interval yi{ yInf, ySup };
		const hotia::Interval range = pow(xi, yi);

		for (size_t sampleIdx = 0; sampleIdx < NumSamples; sampleIdx++)
		{
			// Choose random sample point
			double x0 = RandomBetween(xInf, xSup, specialX);
			
			double y0;
			if (x0 < 0)
			{
				if (yInfRound > ySupRound) continue;
				y0 = RandomIntBetween(yInfRound, ySupRound);
			}
			else y0 = RandomBetween(yInf, ySup, specialY);

			// Evaluate function
			double z0 = MyPow(x0, y0);
			if (std::isnan(z0)) continue;

			// Check if sample is within range
			Trinary within = (range == z0);
			if (within == F) ERROR(std::format("{}\n{}\n({}, {})", xi, yi, x0, y0));
		}
	}

	return 0;
}

int SubsetTest()
{
	// === Parameters ===
	static constexpr size_t NumIntervals = 1'000;
	static constexpr size_t NumSamples = 1000;
	std::uniform_real_distribution<double> xDist{ -10, 10 };
	std::uniform_real_distribution<double> yDist{ -10, 10 };
	std::vector<double> specialX{ -1, 0, 1 };
	std::vector<double> specialY{ -1, 0, 1, 2 };
	// ==================

	for (size_t intIdx = 0; intIdx < NumIntervals; intIdx++)
	{
		auto [xInf, xSup] = RandomInterval(specialX, xDist);
		auto [yInf, ySup] = RandomInterval(specialY, yDist);

		const hotia::Interval xi{ xInf, xSup };
		const hotia::Interval yi{ yInf, ySup };
		const hotia::Interval range = pow(xi, yi);
		const hotia::Interval singleRange = hotia::ToSingle(range);

		for (size_t sampleIdx = 0; sampleIdx < NumSamples; sampleIdx++)
		{
			// Pick random subset
			double x0 = RandomBetween(xInf, xSup, specialX);
			double x1 = RandomBetween(xInf, xSup, specialX);
			double y0 = RandomBetween(yInf, ySup, specialY);
			double y1 = RandomBetween(yInf, ySup, specialY);

			double xsInf = std::min(x0, x1);
			double xsSup = std::max(x0, x1);
			double ysInf = std::min(y0, y1);
			double ysSup = std::max(y0, y1);

			hotia::Interval xs{ xsInf, xsSup };
			hotia::Interval ys{ ysInf, ysSup };

			hotia::Interval subrange = pow(xs, ys);

			if (!hotia::IsSubset(singleRange, subrange)) ERROR(std::format("{}\n{}\n{}\n{}", xi, yi, xs, ys));
		}
	}

	return 0;
}

int main(int argc, char** argv)
{
#if 1
	// Check number of arguments is correct
	if (argc != 2) ERROR("Invalid argument count");

	// Get second argument
	std::string arg{ argv[1] };

	// Convert to integer
	size_t testIdx;
	auto convRes = std::from_chars(arg.data(), arg.data() + arg.size(), testIdx);
	if (convRes.ec != std::errc()) ERROR("Argument could not be parsed");
#else
	size_t testIdx = 1;
#endif

	// Run test
	switch (testIdx)
	{
	case 0: return SampleTest();
	case 1: return SubsetTest();
	default: ERROR("Invalid argument")
	}
}