Julia 1.14.0-rc1, SymbolicAWEModels2 6275641

Problem: grid 10, prestretch true, dyneema true, no wind; without Julia's native code cache and earlier C code; one thread on core 2

| package | solver | tolerance | steps | rejected | setup [s] | first run [s] | setup + first run [s] | best of 3 runs [ms] | per step [µs] | max. displacement [m] | max. error [m] |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CasADi | rodas5p | 8e-05 | 1148 | 54 | 1.12 | 0.256 | 1.38 | 246.12 | 214.4 | 0.1886 | 0.00044 |
| SymbolicAWEModels2 | dnordsieckbdf_schur | 1.0e-5 | 5282 | 13 | 0.43 | 1.54 | 1.97 | 179.76 | 34.0 | 0.1886 | 0.00048 |
| SymbolicAWEModels2 | rodas5p_schur | 0.00012 | 1438 | 6 | 0.29 | 0.82 | 1.11 | 457.48 | 318.1 | 0.1886 | 0.0004 |

Max. error: the largest distance of any node, at any sample, from a reference solution with a tolerance of at most 1e-8, computed with SymbolicAWEModels2

These are the results of two runs of `bench_all`, one for each solver of SymbolicAWEModels2, on an AMD Ryzen 7 7840U with mains power. The row of CasADi is from the first run; in the second one, its best time was 245.77 ms. This version calculates the Jacobian with SIMD, and Rodas5P resumes the step size after a stop, see [rodas5p_comparison.md](rodas5p_comparison.md). It does not have the I controller for Rodas5P yet: with it, `rodas5p_schur` takes 380 ms at a tolerance of 8e-5, with a max. error of 0.00047 m.

- For repeated simulations, `dnordsieckbdf_schur` is the fastest: it takes 27 % less time than CasADi, at a similar error.
- For a single simulation in a new session, `rodas5p_schur` is the fastest, because less code has to be compiled.
