# Hotia TODO list
## Not Completed

#### Testing
- Sample tests with uniform distribution
- 2D sample tests
- Subset tests
- Refactor pow tests to use distribution classes
- Link with ReferenceLambertW
#### Other
- Small interval set optimizations
- Fix functions with discontinuous singularities
- Specialized implementation for pow-ab with single interval inputs.
- Remove multiplicative nudging in logab
- Bug with gamma near poles
- Bug with sleef `exp` and `pow` returning infinity too soon
- Revisit multiplicative constant in logab
- Does `powexp` need BigNudges?
- Fix sleef overflow in `log1p`, `sinh`, `cosh`, `exp`, and `pow` for serial arguments
- Vectorize GCD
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
- Tests for LambertW
- Clean up code in `random` to use another distribution class
- Bug with sinh and cosh above 709
- Bug with W(-1,x) for denormalised arguments
- Special case for `x*0` (broken with infinite intervals)
- Don't compute trig functions if interval is definitely spanning
- Get quadrant from `sin` and `cos` more efficiently
- Double overloads for all functions
- Don't nudge in `add` and `sub` if result is exact
- In 2D functions, check if arguments are points and call the corresponding 1D overload