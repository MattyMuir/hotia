# Hotia TODO list
## In Progress
- Small interval set optimizations
- Fix comparison to consider undefined and empty intervals
- Don't compute trig functions if interval is definitely spanning
- Fix functions with discontinuous singularities

## Completed
- Implement specialized Reduce4 algorithm for use in unary functions
- Scalar overloads for arithmetic operations
- Support empty intervals
- Remove fully undefined intervals in reduce
- Debug safety checks and NaN checks (especially in user-visible code)
- Properly handle division by zero point interval