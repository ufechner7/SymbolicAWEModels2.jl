# Benchmark of kites with flat plates

Made with `examples/bench_kite.jl`: kites on a tether of 150 m with a braked winch, steered to the left and to the right with
the twist of their tips. `kps4x6` and `kps4x50` are the four-point kite KPS4 with 3 plates on 6 or 50 tether segments, and
`wing20x6` is an arc of 20 points, each with a plate and a bridle line, on 6 tether segments.

At equal errors, the fastest solver of this package is 3.1 to 3.4 times faster than the kernel backend of
SymbolicAWEModels.jl. With the same method, `FBDF_schur` is 2.4 to 3.4 times faster. `DNordsieckBDF_schur`, the default
solver of the menu, is 2.6 to 3.4 times faster, and the fastest or nearly the fastest for the short tethers.
`Rodas5P_schur` is the fastest only for the long tether: here it rejects 12 to 21 % of its steps.

Kites: Julia 1.14.0-rc1, ComposableAWEModels.jl 87a724c-dirty, SymbolicAWEModels.jl 492d79b4, AMD Ryzen 9 7950X 16-Core Processor

Simulated time 5 s with 100 samples, one thread on core 2

| kites | package | solver or backend | tolerance | steps | rejected | setup [s] | first run [s] | best of 10 runs [ms] | per step [µs] | max. error [m] |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| kps4x6 | SymbolicAWEModels.jl | kernel | 0.0001 | 571 | 24 | 47.6 | 0.8 | 27.27 | 47.75 | 0.00119 |
| kps4x6 | ComposableAWEModels.jl | FBDF | 0.00043 | 468 | 20 | 5.5 | 1.61 | 14.67 | 31.34 | 0.00116 |
| kps4x6 | ComposableAWEModels.jl | FBDF_schur | 5.3e-5 | 626 | 37 | 5.5 | 1.59 | 9.22 | 14.72 | 0.00124 |
| kps4x6 | ComposableAWEModels.jl | DNordsieckBDF_schur | 4.3e-6 | 944 | 17 | 5.3 | 1.95 | 8.75 | 9.27 | 0.00124 |
| kps4x6 | ComposableAWEModels.jl | Rodas5P_schur | 8.6e-6 | 426 | 111 | 5.7 | 1.78 | 11.14 | 26.14 | 0.00113 |
| kps4x50 | SymbolicAWEModels.jl | kernel | 0.0001 | 1926 | 42 | 47.5 | 0.92 | 145.77 | 75.69 | 0.0045 |
| kps4x50 | ComposableAWEModels.jl | FBDF | 1.0e-5 | 1975 | 42 | 5.5 | 1.68 | 89.95 | 45.54 | 0.00445 |
| kps4x50 | ComposableAWEModels.jl | FBDF_schur | 8.3e-5 | 1974 | 41 | 5.5 | 1.62 | 61.6 | 31.2 | 0.00418 |
| kps4x50 | ComposableAWEModels.jl | DNordsieckBDF_schur | 4.6e-5 | 2963 | 8 | 5.3 | 1.97 | 55.46 | 18.72 | 0.00408 |
| kps4x50 | ComposableAWEModels.jl | Rodas5P_schur | 6.1e-5 | 520 | 68 | 5.7 | 1.84 | 42.57 | 81.87 | 0.00473 |
| wing20x6 | SymbolicAWEModels.jl | kernel | 0.0001 | 585 | 33 | 302.7 | 0.92 | 99.42 | 169.95 | 0.000593 |
| wing20x6 | ComposableAWEModels.jl | FBDF | 3.0e-5 | 665 | 46 | 5.6 | 1.65 | 57.35 | 86.24 | 0.000618 |
| wing20x6 | ComposableAWEModels.jl | FBDF_schur | 2.6e-5 | 675 | 42 | 5.6 | 1.6 | 29.02 | 43.0 | 0.00055 |
| wing20x6 | ComposableAWEModels.jl | DNordsieckBDF_schur | 1.6e-6 | 1104 | 25 | 5.4 | 1.89 | 29.45 | 26.68 | 0.000626 |
| wing20x6 | ComposableAWEModels.jl | Rodas5P_schur | 3.6e-5 | 318 | 77 | 5.7 | 1.83 | 38.63 | 121.47 | 0.000648 |

SymbolicAWEModels.jl uses FBDF. Setup and first run include compilation, but not loading the package. The error is the largest distance of any point, at any sample, from a solution of ComposableAWEModels with a tolerance of at most 1e-9. The first row of each system has the given tolerance. That of the others is adjusted to an error within 10 % of the first one. Several tolerances match, because the error jumps up and down; this is their median.

The setup times of SymbolicAWEModels.jl are from a computer where its precompile workload was switched off. It is on by default,
and then the setup is shorter: about 16 s for KPS4 with 6 tether segments (`sim_kite_saw_clean`). The best times are without
compilation, so this does not affect them.

## The same results as SymbolicAWEModels.jl

For `kps4x6`, with the same steering, the positions of all points at all samples of the 5 s differ by at most 9.6e-6 m
between SymbolicAWEModels.jl at a tolerance of 1e-8 and an accurate solution of this package (1e-10). At a tolerance of 1e-9
there, the difference is 2.9e-6 m, and 1.5e-6 m if this package uses the same approximation of the exponential function in
the density of the air.

## The plates in the Jacobian

Time of one evaluation of the Jacobian, with the plates and with `AeroNone` instead (one core of the same computer):

| kite | with plates [µs] | without [µs] |
|---|---:|---:|
| kps4x6 | 7.9 | 5.6 |
| kps4x50 | 24 | 21 |
| wing20x6 | 33 | 19 |

A plate adds about 0.7 µs. `Rodas5P_schur` needs the Jacobian in each step, `FBDF_schur` only in about every twelfth. So for
the wing with 20 plates, their derivatives take about 12 % of the time of `Rodas5P_schur`, and about 3 % of that of
`FBDF_schur`. They are not calculated with SIMD, which would save only a part of this.

## Systems without a wing

Winches (3 tethers of 20 segments) and 10 pulleys take the same number of steps as before the plates were added (commit
320b3fb). The best times of 60 runs differ by at most 1.4 %, for `FBDF_schur` with the winches, and by less than 1 % for the
other solvers and for the pulleys, which is about as much as from run to run.
