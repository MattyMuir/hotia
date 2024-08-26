# Hotia TODO list
## Not Completed
- Small interval set optimizations
- Don't compute trig functions if interval is definitely spanning
- Fix functions with discontinuous singularities
- Special case for *0 (broken with infinite intervals)
- Specialized implementation for pow-ab with single interval inputs.
- Fix multiplicative nudging for denormalized values
- Definitely looks like logab has bugs (`splitBInfLog` and `splitBSupLog` are unused)
- Remove `PackArray`

## Completed
- Implement specialized Reduce4 algorithm for use in unary functions
- Scalar overloads for arithmetic operations
- Support empty intervals
- Remove fully undefined intervals in reduce
- Debug safety checks and NaN checks (especially in user-visible code)
- Properly handle division by zero point interval
- Fix comparison to consider undefined and empty intervals
- Pass arguments with memory conditions by `std::array&`