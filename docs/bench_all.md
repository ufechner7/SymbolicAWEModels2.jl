Julia 1.14.0-rc1, ComposableAWEModels 38287ca, SymbolicAWEModels.jl fe223362

Problem: grid 10, prestretch true, dyneema true, no wind; without Julia's native code cache and earlier C code; one thread on core 2

| package | solver | tolerance | steps | rejected | setup [s] | first run [s] | setup + first run [s] | best of 3 runs [ms] | per step [µs] | max. displacement [m] | max. error [m] |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CasADi | rodas5p | 8e-05 | 1148 | 54 | 1.2 | 0.246 | 1.45 | 242.47 | 211.2 | 0.1886 | 0.00044 |
| ComposableAWEModels | dnordsieckbdf_schur | 1.0e-5 | 5244 | 14 | 0.42 | 1.55 | 1.97 | 185.23 | 35.3 | 0.1886 | 0.00046 |
| SymbolicAWEModels.jl (monolith) | fbdf | 0.0001 | 4365 | 152 | 94.53 | 11.89 | 106.42 | 10544.89 | 2415.8 | 0.1886 | 0.00044 |
| SymbolicAWEModels.jl (kernel) | fbdf | 0.0001 | 4290 | 156 | 12.99 | 1.09 | 14.08 | 823.16 | 191.9 | 0.1886 | 0.00045 |

Max. error: the largest distance of any node, at any sample, from a reference solution with a tolerance of at most 1e-8, computed with ComposableAWEModels
