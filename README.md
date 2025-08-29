# Hotia

Hotia (Highly Optimized Tupper Interval Arithmetic) is a fast [Tupper Interval Arithmetic](https://www.dgp.toronto.edu/~mooncake/papers/SIGGRAPH2001_Tupper.pdf) library optimized for the AVX2 instruction set.
## Development Progress

🟢: Extensively Tested
🔵: Complete
🟡: In Progress
🔴: Not Started

## Interval

| Feature         | Status | Feature             | Status | Feature            | Status | Feature             | Status |
| --------------- | ------ | ------------------- | ------ | ------------------ | ------ | ------------------- | ------ |
| $a+b$           | 🔵     | $\text{erf}(x)$     | 🔵     | $\tan(x)$          | 🔵     | $\cot(x)$           | 🔴     |
| $a-b$           | 🔵     | $\text{erfc}(x)$    | 🔵     | $\arcsin(x)$       | 🔵     | $\text{arccsc}(x)$  | 🔴     |
| $a \times b$    | 🔵     | $\lfloor x \rfloor$ | 🔵     | $\arccos(x)$       | 🔵     | $\text{arcsec}(x)$  | 🔴     |
| $a / b$         | 🔵     | $\lceil x \rceil$   | 🔵     | $\arctan(x)$       | 🔵     | $\text{arccot}(x)$  | 🔴     |
| $-x$            | 🔵     | $\text{round}(x)$   | 🔵     | $\sinh(x)$         | 🔵     | $\text{csch}(x)$    | 🔴     |
| $a^b$           | 🔵     | $\text{trunc}(x)$   | 🔵     | $\cosh(x)$         | 🔵     | $\text{sech}(x)$    | 🔴     |
| $\exp(x)$       | 🔵     | $\text{mod}(a, b)$  | 🔴     | $\tanh(x)$         | 🔵     | $\text{coth}(x)$    | 🔴     |
| $\sqrt x$       | 🔵     | $\text{sign}(x)$    | 🔵     | $\text{arsinh}(x)$ | 🔵     | $\text{arccsch}(x)$ | 🔴     |
| $\log(x)$       | 🔵     | $\min(a, b)$        | 🔵     | $\text{arcosh}(x)$ | 🔵     | $\text{arcsech}(x)$ | 🔴     |
| $\log_a(b)$     | 🔵     | $\max(a, b)$        | 🔵     | $\text{artanh}(x)$ | 🔵     | $\text{arccoth}(x)$ | 🔴     |
| $\vert x \vert$ | 🔵     | $\sin(x)$           | 🔵     | $\csc(x)$          | 🔴     | $\arctan_2(a,b)$    | 🔴     |
| $x!$            | 🔵     | $\cos(x)$           | 🔵     | $\sec(x)$          | 🔴     | $W(x)$              | 🔵     |
|                 |        |                     |        |                    |        | $\gcd(a,b)$         | 🔵     |
## Double

| Feature         | Status | Feature             | Status | Feature            | Status | Feature             | Status |
| --------------- | ------ | ------------------- | ------ | ------------------ | ------ | ------------------- | ------ |
| $a+b$           | 🔵     | $\text{erf}(x)$     | 🔵     | $\tan(x)$          | 🔵     | $\cot(x)$           | 🔴     |
| $a-b$           | 🔵     | $\text{erfc}(x)$    | 🔵     | $\arcsin(x)$       | 🔵     | $\text{arccsc}(x)$  | 🔴     |
| $a \times b$    | 🔵     | $\lfloor x \rfloor$ | 🔵     | $\arccos(x)$       | 🔵     | $\text{arcsec}(x)$  | 🔴     |
| $a / b$         | 🔵     | $\lceil x \rceil$   | 🔵     | $\arctan(x)$       | 🔵     | $\text{arccot}(x)$  | 🔴     |
| $-a$            | 🔵     | $\text{round}(x)$   | 🔵     | $\sinh(x)$         | 🔵     | $\text{csch}(x)$    | 🔴     |
| $a^b$           | 🔵     | $\text{trunc}(x)$   | 🔵     | $\cosh(x)$         | 🔵     | $\text{sech}(x)$    | 🔴     |
| $e^x$           | 🔵     | $\text{mod}(a, b)$  | 🔴     | $\tanh(x)$         | 🔵     | $\text{coth}(x)$    | 🔴     |
| $\sqrt x$       | 🔵     | $\text{sign}(x)$    | 🔵     | $\text{arsinh}(x)$ | 🔵     | $\text{arccsch}(x)$ | 🔴     |
| $\log(x)$       | 🔵     | $\min(a, b)$        | 🔵     | $\text{arcosh}(x)$ | 🔵     | $\text{arcsech}(x)$ | 🔴     |
| $\log_a(b)$     | 🔵     | $\max(a, b)$        | 🔵     | $\text{artanh}(x)$ | 🔵     | $\text{arccoth}(x)$ | 🔴     |
| $\vert x \vert$ | 🔵     | $\sin(x)$           | 🔵     | $\csc(x)$          | 🔴     | $\arctan_2(a,b)$    | 🔴     |
| $x!$            | 🔵     | $\cos(x)$           | 🔵     | $\sec(x)$          | 🔴     | $W(x)$              | 🔵     |
|                 |        |                     |        |                    |        | $\gcd(a,b)$         | 🔵     |
