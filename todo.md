# Hotia TODO list
## In Progress
- Small interval set optimizations
- Fix comparison to consider undefined and empty intervals
- Don't compute trig functions if interval is definitely spanning
- Fix functions with discontinuous singularities
- Special case for *0
- Pass arguments with memory conditions by `std::array&`
- Specialized implementation for pow-ab with single interval inputs.
- Fix multiplicative nudging for denormalized values

## Completed
- Implement specialized Reduce4 algorithm for use in unary functions
- Scalar overloads for arithmetic operations
- Support empty intervals
- Remove fully undefined intervals in reduce
- Debug safety checks and NaN checks (especially in user-visible code)
- Properly handle division by zero point interval