#pragma once
#include <vector>
#include <random>

#include "../Interval/Interval.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

template <template<typename> class DistTy>
class SubsetDistribution
{
public:
	SubsetDistribution(const Interval& parent)
	{
		Interval reduced = Reduce4(parent.infs, parent.sups, parent.def.data(), parent.allDef, parent.allCont, parent.intNum);
		numDist = std::uniform_int_distribution<size_t>{ 0, reduced.intNum };

		for (size_t intIdx = 0; intIdx < reduced.intNum; intIdx++)
		{
			SingleInterval i = reduced[intIdx];
			dists.push_back(DistTy{ i.inf, i.sup });
		}
	}

	template <typename Engine>
	Interval operator()(Engine& eng)
	{
		std::uniform_real_distribution<float> fDist{ 0.0f, 1.0f };

		std::vector<std::pair<double, double>> ret;
		for (size_t intIdx = 0; intIdx < dists.size(); intIdx++)
		{
			if (fDist(eng) > 0.5f) continue;
			double x0 = dists[intIdx](eng);
			double x1 = dists[intIdx](eng);
			ret.emplace_back(std::min(x0, x1), std::max(x0, x1));
		}

		return Interval{ ret };
	}

protected:
	std::uniform_int_distribution<size_t> numDist;
	std::vector<DistTy<double>> dists;
};

} // End namespace hotia