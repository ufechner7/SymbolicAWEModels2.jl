Julia 1.14.0-rc1, ComposableAWEModels d6ab33d

Problem: grid 10, prestretch true, dyneema true, no wind; without Julia's native code cache and earlier C code; one thread on core 2

| package | solver | tolerance | steps | rejected | setup [s] | first run [s] | setup + first run [s] | best of 3 runs [ms] | per step [µs] | max. displacement [m] | max. error [m] |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CasADi | rodas5p | 8e-05 | 1148 | 54 | 1.2 | 0.256 | 1.46 | 253.54 | 220.9 | 0.1886 | 0.00044 |
| ComposableAWEModels | dnordsieckbdf_schur | 1.0e-5 | 5241 | 8 | 0.42 | 1.5 | 1.92 | 103.64 | 19.8 | 0.1886 | 0.00048 |
| ComposableAWEModels | rodas5p_schur | 8.0e-5 | 1111 | 97 | 0.29 | 0.58 | 0.87 | 185.33 | 166.8 | 0.1886 | 0.00047 |

Max. error: the largest distance of any node, at any sample, from a reference solution with a tolerance of at most 1e-8, computed with ComposableAWEModels

These are the results of two runs of `bench_all`, one for each solver of ComposableAWEModels, on an AMD Ryzen 7 7840U with mains power. The row of CasADi is from the first run; in the second one, its best time was 249.34 ms. This version calculates the Jacobian with SIMD, factors the matrix with blocks of 3 × 3 numbers, and uses an I controller for the step size of Rodas5P. See [rodas5p_comparison.md](rodas5p_comparison.md) for the effect of each change.

- For repeated simulations, `dnordsieckbdf_schur` is the fastest: it takes 59 % less time than CasADi, at a similar error. `rodas5p_schur` takes 27 % less time than CasADi.
- For a single simulation in a new session, `rodas5p_schur` is the fastest, because less code has to be compiled.
