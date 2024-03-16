# Hotia

Hotia (Highly Optimized Tupper Interval Arithmetic) is a fast [Tupper Interval Arithmetic](https://www.dgp.toronto.edu/~mooncake/papers/SIGGRAPH2001_Tupper.pdf) library optimized for the AVX2 instruction set.
## Development Progress

🟢: Extensively Tested
🔵: Complete
🟡: In Progress
🔴: Not Started

| Feature      | Status | Feature             | Status |
| ------------ | ------ | ------------------- | ------ |
| $a+b$        | 🔵     | $\arctan_2(a,b)$    | 🔴     |
| $a-b$        | 🔵     | $\vert x \vert$     | 🔵     |
| $a \times b$ | 🔵     | $\min(a,b)$         | 🔴     |
| $a / b$      | 🔵     | $\max(a,b)$         | 🔴     |
| $-a$         | 🔵     | $\lfloor x \rfloor$ | 🔴     |
| $\sin(x)$    | 🔵     | $\lceil x \rceil$   | 🔴     |
| $\cos(x)$    | 🔵     | $\text{round}(x)$   | 🔴     |
| $\tan(x)$    | 🔵     | $\text{mod}(a, b)$  | 🔴     |
| $\sqrt{x}$   | 🔵     | $\text{sign}(x)$    | 🔵     |
| $a^b$        | 🔴     | $x!$                | 🔴     |
| $e^x$        | 🔵     | $\sinh(x)$          | 🔵     |
| $\log(x)$    | 🔵     | $\cosh(x)$          | 🔵     |
| $\log_a(b)$  | 🔴     | $\tanh(x)$          | 🔵     |
| $\arcsin(x)$ | 🔵     | $\text{arsinh}(x)$  | 🔵     |
| $\arccos(x)$ | 🔵     | $\text{arcosh}(x)$  | 🔵     |
| $\arctan(x)$ | 🔵     | $\text{artanh}(x)$  | 🔴     |
