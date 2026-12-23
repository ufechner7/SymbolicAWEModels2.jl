Julia 1.14.0-rc1, SymbolicAWEModels2 9929ce7 with local changes, SymbolicAWEModels.jl fe223362

Problem: grid 10, prestretch false; without Julia's native code cache and earlier C code; one thread on core 2

| package | solver | tolerance | steps | rejected | setup [s] | first run [s] | setup + first run [s] | best of 3 runs [ms] | per step [µs] | max. displacement [m] | max. error [m] |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CasADi | rodas5p | 0.0016 | 347 | 4 | 1.09 | 0.07 | 1.16 | 69.39 | 200.0 | 1.9764 | 0.0008 |
| SymbolicAWEModels2 | fbdf | 0.0001 | 1978 | 33 | 0.27 | 0.57 | 0.84 | 214.36 | 108.4 | 1.9762 | 0.00082 |
| SymbolicAWEModels.jl (kernel) | fbdf | 0.0001 | 1980 | 40 | 13.09 | 0.42 | 13.51 | 396.86 | 200.4 | 1.9762 | 0.00078 |

Max. error: the largest distance of any node, at any sample, from a reference solution with a tolerance of at most 1e-8, computed with SymbolicAWEModels2
