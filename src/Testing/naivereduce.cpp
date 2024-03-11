#include "naivereduce.h"

#include <algorithm>

namespace hotia
{

inline bool Overlaps(const SingleInterval& first, const SingleInterval& second)
{
    return (first.sup >= second.inf) && (first.inf <= second.sup);
}

inline SingleInterval Merge(const SingleInterval& first, const SingleInterval& second)
{
    double newInf = std::min(first.inf, second.inf);
    double newSup = std::max(first.sup, second.sup);
    Trinary newDef = Trinary::AndOr(first.def, second.def);

    return { newInf, newSup, newDef };
}

inline bool DoOneReduction(std::vector<SingleInterval>& intervals)
{
    for (size_t idx1 = 0; idx1 < intervals.size(); idx1++)
    {
        for (size_t idx2 = idx1 + 1; idx2 < intervals.size(); idx2++)
        {
            if (!Overlaps(intervals[idx1], intervals[idx2])) continue;

            // Merge intervals
            intervals[idx1] = Merge(intervals[idx1], intervals[idx2]);
            intervals.erase(intervals.begin() + idx2);
            return true;
        }
    }
    return false;
}

SingleInterval MergeMany(auto begin, auto end)
{
    SingleInterval merged = *begin;

    auto it = ++begin;
    while (it != end)
    {
        merged = Merge(merged, *it);
        it++;
    }

    return merged;
}

Interval NaiveReduce(const std::vector<SingleInterval>& intervals, bool allDef, bool allCont)
{
    // Copy argument into return
    auto reduced = intervals;

    // Remove undefined intervals
    auto isUndefined = [](const SingleInterval& interval) { return interval.def == F; };
    bool anyUndefined = std::ranges::any_of(reduced, isUndefined);
    allDef &= !anyUndefined;
    std::erase_if(reduced, isUndefined);

    if (reduced.size() == 0) return Interval::Empty();

    // Reduction
    while (DoOneReduction(reduced)) {}

    // Trim to size 4
    if (reduced.size() > 4)
    {
        allCont = false;

        // Sort remaining intervals
        auto intervalOrder = [](const SingleInterval& a, const SingleInterval& b) {
            return a.inf < b.inf;
            };
        std::ranges::sort(reduced, intervalOrder);

        // Merge all past 3
        SingleInterval merged = MergeMany(reduced.begin() + 3, reduced.end());
        reduced[3] = merged;

        // Erase remaining
        reduced.erase(reduced.begin() + 4, reduced.end());
    }

    // Package into interval
    double newInfs[4], newSups[4];
    std::array<Trinary, 4> newDef;
    for (size_t i = 0; i < reduced.size(); i++)
    {
        newInfs[i] = reduced[i].inf;
        newSups[i] = reduced[i].sup;
        newDef[i] = reduced[i].def;
    }

    return Interval{ _mm256_loadu_pd(newInfs), _mm256_loadu_pd(newSups), reduced.size(), newDef, allDef, allCont };
}

} // End namespace hotia