# Benchmark of tethers on winches

Made with `examples/bench_winch.jl`: a mass of 10 kg on 1 or 3 tethers of 20 or 100 segments, each on a winch, in the wind.
At equal errors, the fastest solver of this package is `Rodas5P_schur` in all cases, 3 to 7 times faster than the kernel
backend of SymbolicAWEModels.jl. With the same method, `FBDF_schur` is 2.3 to 2.6 times faster.
`DNordsieckBDF_schur`, the default solver of the menu, is 2.9 to 3 times faster.

At a tolerance of 1e-8, the positions of both packages are within 1e-6 m of the same accurate solution, for 1 and 3 winches
with 20 segments per tether.

Winches: Julia 1.14.0-rc1, ComposableAWEModels.jl 451a7d1-dirty, SymbolicAWEModels.jl 492d79b4, AMD Ryzen 9 7950X 16-Core Processor

Simulated time 5 s with 100 samples, one thread on core 2

| winches | package | solver or backend | tolerance | steps | rejected | setup [s] | first run [s] | best of 10 runs [ms] | per step [µs] | max. error [m] |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1x20 | ComposableAWEModels.jl | FBDF | 0.0001 | 577 | 15 | 3.5 | 1.32 | 7.29 | 12.63 | 0.000349 |
| 1x20 | ComposableAWEModels.jl | FBDF_schur | 0.00011 | 585 | 16 | 3.4 | 1.37 | 3.89 | 6.64 | 0.00036 |
| 1x20 | ComposableAWEModels.jl | DNordsieckBDF_schur | 2.6e-5 | 948 | 2 | 3.2 | 1.6 | 2.97 | 3.14 | 0.000357 |
| 1x20 | ComposableAWEModels.jl | Rodas5P_schur | 0.0005 | 117 | 3 | 3.6 | 1.57 | 2.52 | 21.54 | 0.000335 |
| 1x20 | SymbolicAWEModels.jl | kernel | 9.3e-5 | 594 | 20 | 34.5 | 0.74 | 9.0 | 15.15 | 0.000383 |
| 3x20 | ComposableAWEModels.jl | FBDF | 7.9e-5 | 537 | 23 | 3.4 | 1.39 | 20.08 | 37.38 | 0.000337 |
| 3x20 | ComposableAWEModels.jl | FBDF_schur | 8.3e-5 | 522 | 19 | 3.4 | 1.37 | 9.31 | 17.84 | 0.000373 |
| 3x20 | ComposableAWEModels.jl | DNordsieckBDF_schur | 1.5e-5 | 900 | 4 | 3.2 | 1.61 | 7.99 | 8.88 | 0.00035 |
| 3x20 | ComposableAWEModels.jl | Rodas5P_schur | 0.00025 | 121 | 3 | 3.6 | 1.57 | 7.38 | 60.98 | 0.000351 |
| 3x20 | SymbolicAWEModels.jl | kernel | 9.3e-5 | 539 | 13 | 35.2 | 0.76 | 23.08 | 42.82 | 0.000344 |
| 1x100 | ComposableAWEModels.jl | FBDF | 0.00014 | 1881 | 33 | 3.5 | 1.47 | 94.06 | 50.01 | 0.00034 |
| 1x100 | ComposableAWEModels.jl | FBDF_schur | 0.00012 | 1865 | 36 | 3.5 | 1.41 | 52.42 | 28.11 | 0.000331 |
| 1x100 | ComposableAWEModels.jl | DNordsieckBDF_schur | 2.3e-5 | 3181 | 6 | 3.2 | 1.64 | 41.43 | 13.02 | 0.000333 |
| 1x100 | ComposableAWEModels.jl | Rodas5P_schur | 0.0005 | 168 | 12 | 3.5 | 1.59 | 17.3 | 102.97 | 0.000365 |
| 1x100 | SymbolicAWEModels.jl | kernel | 0.00014 | 1821 | 34 | 34.8 | 0.98 | 121.21 | 66.56 | 0.000383 |
| 3x100 | ComposableAWEModels.jl | FBDF | 7.0e-5 | 1228 | 16 | 3.6 | 1.69 | 204.53 | 166.55 | 0.000317 |
| 3x100 | ComposableAWEModels.jl | FBDF_schur | 8.1e-5 | 1221 | 24 | 3.5 | 1.54 | 100.05 | 81.94 | 0.000339 |
| 3x100 | ComposableAWEModels.jl | DNordsieckBDF_schur | 2.0e-5 | 2126 | 5 | 3.2 | 1.69 | 91.25 | 42.92 | 0.000332 |
| 3x100 | ComposableAWEModels.jl | Rodas5P_schur | 0.00028 | 177 | 6 | 3.7 | 1.72 | 49.33 | 278.72 | 0.000345 |
| 3x100 | SymbolicAWEModels.jl | kernel | 7.2e-5 | 1285 | 23 | 38.5 | 1.1 | 260.86 | 203.0 | 0.000366 |

SymbolicAWEModels.jl uses FBDF. Setup and first run include compilation, but not loading the package. The error is the largest distance of any point, at any sample, from a solution of ComposableAWEModels with a tolerance of at most 1e-9. The first row has the given tolerance. That of the others is adjusted to an error within 10 % of the first one. Several tolerances match, because the error jumps up and down; this is their median.

The setup times of SymbolicAWEModels.jl are from a computer where its precompile workload was switched off. It is on by default,
and then the setup is shorter: about 16 s for KPS4 with 6 tether segments (`sim_kite_saw_clean`). The best times are without
compilation, so this does not affect them.
