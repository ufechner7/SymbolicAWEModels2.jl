Julia 1.14.0-rc1, SymbolicAWEModels2 4bf5e72, SymbolicAWEModels.jl fe223362

Problem: grid 10, prestretch false; without Julia's native code cache and earlier C code; one thread on core 2

| package | solver | tolerance | steps | rejected | setup [s] | first run [s] | setup + first run [s] | best of 3 runs [ms] | per step [µs] | max. displacement [m] | max. error [m] |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CasADi | rodas5p | 0.0016 | 347 | 4 | 1.1 | 0.07 | 1.17 | 69.45 | 200.1 | 1.9764 | 0.0008 |
| SymbolicAWEModels2 | fbdf | 0.0001 | 1978 | 33 | 0.27 | 0.58 | 0.85 | 214.98 | 108.7 | 1.9762 | 0.00082 |
| SymbolicAWEModels.jl (kernel) | fbdf | 0.0001 | 1980 | 40 | 13.26 | 0.42 | 13.68 | 399.67 | 201.9 | 1.9762 | 0.00078 |

Max. error: the largest distance of any node, at any sample, from a reference solution with a tolerance of at most 1e-8, computed with SymbolicAWEModels2
