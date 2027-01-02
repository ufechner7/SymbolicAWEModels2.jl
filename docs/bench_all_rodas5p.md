Julia 1.14.0-rc1, ComposableAWEModels 026de80 with local changes

Problem: grid 10, prestretch true, dyneema true, no wind; without Julia's native code cache and earlier C code; one thread on core 2

| package | solver | tolerance | steps | rejected | setup [s] | first run [s] | setup + first run [s] | best of 3 runs [ms] | per step [µs] | max. displacement [m] | max. error [m] |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CasADi | rodas5p | 8e-05 | 1148 | 54 | 1.11 | 0.241 | 1.35 | 240.55 | 209.5 | 0.1886 | 0.00044 |
| ComposableAWEModels | rodas5p | 0.00012 | 1655 | 6 | 0.28 | 1.28 | 1.56 | 918.61 | 555.0 | 0.1886 | 0.0004 |

Max. error: the largest distance of any node, at any sample, from a reference solution with a tolerance of at most 1e-8, computed with ComposableAWEModels
