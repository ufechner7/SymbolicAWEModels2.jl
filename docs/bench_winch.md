# Benchmark of tethers on winches

Made with `examples/bench_winch.jl`: a mass of 10 kg on 1 or 3 tethers of 20 or 100 segments, each on a winch, in the wind.
At equal errors, the fastest solver of this package is `Rodas5P_schur` in all cases, 3 to 7 times faster than the kernel
backend of SymbolicAWEModels.jl. With the same method, `FBDF_schur` is 2.3 to 2.7 times faster.
`DNordsieckBDF_schur`, the default solver of the menu, is 2.8 times faster in all four cases. The backend monolith was only
measured for the smallest system.

At a tolerance of 1e-8, the positions of both packages are within 1e-6 m of the same accurate solution, for 1 and 3 winches
with 20 segments per tether.

Winches: Julia 1.14.0-rc1, SymbolicAWEModels2.jl 4f89322-dirty, SymbolicAWEModels.jl 492d79b4, AMD Ryzen 9 7950X 16-Core Processor

Simulated time 5 s with 100 samples, one thread on core 2

| winches | package | solver or backend | tolerance | steps | rejected | setup [s] | first run [s] | best of 10 runs [ms] | per step [µs] | max. error [m] |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1x20 | SymbolicAWEModels2.jl | FBDF | 0.0001 | 568 | 15 | 3.4 | 1.31 | 7.54 | 13.28 | 0.000405 |
| 1x20 | SymbolicAWEModels2.jl | FBDF_schur | 0.00011 | 586 | 17 | 3.4 | 1.27 | 3.97 | 6.78 | 0.000425 |
| 1x20 | SymbolicAWEModels2.jl | DNordsieckBDF_schur | 3.5e-5 | 947 | 2 | 3.2 | 1.59 | 3.23 | 3.41 | 0.000377 |
| 1x20 | SymbolicAWEModels2.jl | Rodas5P_schur | 0.00057 | 116 | 3 | 3.5 | 1.48 | 2.65 | 22.86 | 0.000405 |
| 1x20 | SymbolicAWEModels.jl | monolith | 0.00011 | 573 | 18 | 40.9 | 0.94 | 19.85 | 34.65 | 0.000425 |
| 1x20 | SymbolicAWEModels.jl | kernel | 9.3e-5 | 594 | 20 | 34.9 | 0.75 | 9.05 | 15.23 | 0.000383 |
| 3x20 | SymbolicAWEModels2.jl | FBDF | 0.00011 | 509 | 10 | 3.4 | 1.32 | 17.8 | 34.97 | 0.000443 |
| 3x20 | SymbolicAWEModels2.jl | FBDF_schur | 0.00011 | 500 | 16 | 3.5 | 1.28 | 8.85 | 17.7 | 0.000374 |
| 3x20 | SymbolicAWEModels2.jl | DNordsieckBDF_schur | 2.1e-5 | 915 | 3 | 3.2 | 1.61 | 8.33 | 9.1 | 0.0004 |
| 3x20 | SymbolicAWEModels2.jl | Rodas5P_schur | 0.00033 | 120 | 3 | 3.6 | 1.5 | 7.7 | 64.19 | 0.000435 |
| 3x20 | SymbolicAWEModels.jl | kernel | 9.6e-5 | 526 | 21 | 35.5 | 0.8 | 23.75 | 45.15 | 0.000366 |
| 1x100 | SymbolicAWEModels2.jl | FBDF | 0.00016 | 1812 | 27 | 3.5 | 1.46 | 91.69 | 50.6 | 0.000375 |
| 1x100 | SymbolicAWEModels2.jl | FBDF_schur | 0.00016 | 1849 | 32 | 3.5 | 1.39 | 53.88 | 29.14 | 0.000378 |
| 1x100 | SymbolicAWEModels2.jl | DNordsieckBDF_schur | 1.7e-5 | 3211 | 4 | 3.2 | 1.64 | 42.99 | 13.39 | 0.000378 |
| 1x100 | SymbolicAWEModels2.jl | Rodas5P_schur | 0.0005 | 168 | 12 | 3.6 | 1.58 | 17.33 | 103.14 | 0.000365 |
| 1x100 | SymbolicAWEModels.jl | kernel | 0.00016 | 1909 | 46 | 35.1 | 0.86 | 122.22 | 64.02 | 0.000425 |
| 3x100 | SymbolicAWEModels2.jl | FBDF | 0.00011 | 1223 | 19 | 3.5 | 1.68 | 208.82 | 170.74 | 0.000435 |
| 3x100 | SymbolicAWEModels2.jl | FBDF_schur | 9.3e-5 | 1301 | 32 | 3.5 | 1.56 | 102.6 | 78.87 | 0.000433 |
| 3x100 | SymbolicAWEModels2.jl | DNordsieckBDF_schur | 3.0e-5 | 1920 | 1 | 3.2 | 1.68 | 86.16 | 44.87 | 0.00041 |
| 3x100 | SymbolicAWEModels2.jl | Rodas5P_schur | 0.00033 | 171 | 7 | 3.6 | 1.8 | 48.92 | 286.06 | 0.000393 |
| 3x100 | SymbolicAWEModels.jl | kernel | 8.1e-5 | 1210 | 21 | 39.2 | 1.0 | 240.08 | 198.41 | 0.000432 |

SymbolicAWEModels.jl uses FBDF. Setup and first run include compilation, but not loading the package. The error is the largest distance of any point, at any sample, from a solution of SymbolicAWEModels2 with a tolerance of at most 1e-9. The first row has the given tolerance. That of the others is adjusted to an error within 10 % of the first one. Several tolerances match, because the error jumps up and down; this is their median.
