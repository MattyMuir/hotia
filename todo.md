# Hotia TODO list
## Not Completed

#### Testing
- Tests for LambertW
- Sample tests with normal distribution
- 2D sample tests
- Subset tests
- Clean up code in `random` to use another distribution class

#### Other
- Small interval set optimizations
- Don't compute trig functions if interval is definitely spanning
- Fix functions with discontinuous singularities
- Special case for `x*0` (broken with infinite intervals)
- Specialized implementation for pow-ab with single interval inputs.
- Remove multiplicative nudging in logab
- Get quadrant from `sin` and `cos` more efficiently

## Completed
- Implement specialized Reduce4 algorithm for use in unary functions
- Scalar overloads for arithmetic operations
- Support empty intervals
- Remove fully undefined intervals in reduce
- Debug safety checks and NaN checks (especially in user-visible code)
- Properly handle division by zero point interval
- Fix comparison to consider undefined and empty intervals
- Pass arguments with memory conditions by `std::array&`
- Definitely looks like logab has bugs (`splitBInfLog` and `splitBSupLog` are unused)
- Fix multiplicative nudging for denormalized values
- Remove `PackArray`