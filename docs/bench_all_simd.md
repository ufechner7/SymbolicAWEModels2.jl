Julia 1.14.0-rc1, SymbolicAWEModels2 6275641 (`dnordsieckbdf_schur`) and 48033a8 (`rodas5p_schur`)

Problem: grid 10, prestretch true, dyneema true, no wind; without Julia's native code cache and earlier C code; one thread on core 2

| package | solver | tolerance | steps | rejected | setup [s] | first run [s] | setup + first run [s] | best of 3 runs [ms] | per step [µs] | max. displacement [m] | max. error [m] |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CasADi | rodas5p | 8e-05 | 1148 | 54 | 1.12 | 0.256 | 1.38 | 246.12 | 214.4 | 0.1886 | 0.00044 |
| SymbolicAWEModels2 | dnordsieckbdf_schur | 1.0e-5 | 5282 | 13 | 0.43 | 1.54 | 1.97 | 179.76 | 34.0 | 0.1886 | 0.00048 |
| SymbolicAWEModels2 | rodas5p_schur | 8.0e-5 | 1111 | 97 | 0.29 | 0.78 | 1.07 | 380.46 | 342.4 | 0.1886 | 0.00047 |

Max. error: the largest distance of any node, at any sample, from a reference solution with a tolerance of at most 1e-8, computed with SymbolicAWEModels2

These are the results of two runs of `bench_all`, one for each solver of SymbolicAWEModels2, on an AMD Ryzen 7 7840U with mains power. The row of CasADi is from the first run; in the second one, its best time was 253.80 ms. Both versions calculate the Jacobian with SIMD. The second one also uses an I controller for the step size of Rodas5P, which does not affect `dnordsieckbdf_schur`. With the PI controller used before, `rodas5p_schur` took 457 ms at a tolerance of 1.2e-4, with a max. error of 0.0004 m. These results are from before the LU with 3 × 3 blocks, which makes both solvers of this package faster: see [rodas5p_comparison.md](rodas5p_comparison.md).

- For repeated simulations, `dnordsieckbdf_schur` is the fastest: it takes 27 % less time than CasADi, at a similar error.
- For a single simulation in a new session, `rodas5p_schur` is the fastest, because less code has to be compiled.
