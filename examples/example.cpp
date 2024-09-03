#include <vector>
#include <limits>

#include <hotia.h>

#include "../src/Reduction/reduction.h"
#include "../src/Testing/ReductionSet.h"
#include "../src/Testing/naivereduce.h"
#include "../src/Utility/nudge.h"

void SpeedTest()
{
	static constexpr size_t DataNum = 1'000;
	static constexpr size_t Iter = 8'000;

	// Prepare data
	std::uniform_real_distribution<double> dist{ -0.3678794411, 10 };
	std::vector<hotia::Interval> data;
	for (size_t i = 0; i < DataNum; i++)
		data.push_back(hotia::RandomClean(4, dist));

	// Test
	hotia::Interval c{ 0.0, 0.0 };

	TIMER(t);
	for (size_t iter = 0; iter < Iter; iter++)
	{
		for (size_t i = 0; i < DataNum - 1; i++)
			c = hotia::lambertw(0, data[i]);
	}
	STOP_LOG(t);

	std::cout << std::format("{}\n", c);
}

void ReductionTest()
{
	std::cout << "Checking...!\n";
	for (;;)
	{
		hotia::ReductionSet set = hotia::RandomSet();

		/*
		hotia::ReductionSet set;
		set.infs[0] = _mm256_setr_pd(-Infinity, -0.65, 0, 0);
		set.sups[0] = _mm256_setr_pd(Infinity, 0.23, 0, 0);
		set.def = { F, F };
		set.allDef = false;
		set.allCont = true;
		set.intNum = 2;
		*/

		// === Naive Reduce ===
		auto setVec = hotia::SetToVector(set);
		hotia::Interval naive = hotia::NaiveReduce(setVec, set.allDef, set.allCont);

		// === Fast Reduce ===
		hotia::Interval fast = hotia::Reduce(set.infs, set.sups, set.def, set.allDef, set.allCont, set.intNum);

		if (!hotia::EqualRepresentation(naive, fast))
		{
			std::cout << "Error :( " << set.intNum << '\n';
		}
	}
}

int main()
{
	/*
	Parent:
	d: false c: false
	[-3.9394147476832074e-39, 1.5386634031335546e-192] d:TF
	[-1.3654086167230982e-291, 1.6691352461630312e-92] d:F
	[-0.5066789551705512, -6.793202328895605e-30] d:TF
	Parent Range:
	d: false c: false
	[-0.531328292631748, -6.793202328895603e-30] d:TF
	[-3.9394147476832093e-39, 1.5386634031335554e-192] d:TF
	 Sample:
	-0.5066789551705512
	 SampleValue:
	[-0.5313282926317481, -0.531328292631748]
	*/

	hotia::Interval parent{ -0.5066789551705512, -6.793202328895605e-30 };
	hotia::Interval parentRange = asin(parent);

	std::cout << std::format("{}\n", parentRange);

	double x = -0.53132829263174775;
	double xn = -0.53132829263174797;
}