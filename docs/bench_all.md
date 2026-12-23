Julia 1.14.0-rc1, SymbolicAWEModels2 92910bb, SymbolicAWEModels.jl fe223362

Problem: grid 10, prestretch false; without Julia's native code cache and earlier C code; one thread on core 2

| package | solver | tolerance | steps | rejected | setup [s] | first run [s] | setup + first run [s] | best of 3 runs [ms] | per step [µs] | max. displacement [m] | max. error [m] |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CasADi | rodas5p | 0.0016 | 347 | 4 | 1.11 | 0.069 | 1.18 | 68.99 | 198.8 | 1.9764 | 0.0008 |
| SymbolicAWEModels2 | rodas5p | 0.015 | 399 | 3 | 0.27 | 0.47 | 0.74 | 226.05 | 566.5 | 1.9763 | 0.00077 |
| SymbolicAWEModels.jl (kernel) | fbdf | 0.0001 | 1980 | 40 | 13.12 | 0.42 | 13.54 | 398.47 | 201.2 | 1.9762 | 0.00078 |

Max. error: the largest distance of any node, at any sample, from a reference solution with a tolerance of at most 1e-8, computed with SymbolicAWEModels2
