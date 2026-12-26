# Benchmark of kites with ContinuousAero

Made with `examples/bench_continuous_aero.jl`: kites with panels that are solved with VortexStepMethod.jl, flying for 5 s with a
braked winch and without steering. `2plate` is the kite with two plates of the tests, with 10 panels, and `v3` the V3 kite of
V3Kite.jl on 250 m of tether, with 72 panels. The circulation is solved after each sample, every 0.05 s of simulated time, and
the forces of the panels follow the motion of the kite in between. The points have no `body_frame_damping`, in both packages.

At equal errors, `DNordsieckBDF_schur` is the fastest solver: 3.9 times faster than the kernel backend of SymbolicAWEModels.jl
for `2plate`, and 2.2 times for `v3`. `FBDF_schur`, the same method as there, is 2.3 and 1.8 times faster, and `Rodas5P_schur`
2.9 and 1.8 times. Both packages need nearly the same time to solve the circulation, with the same code. Without that, the
factors of `DNordsieckBDF_schur` are 6.3 and 3.2. For `v3`, the circulation takes 47 % of its time, about 3.1 ms per solve.

Kites: Julia 1.14.0-rc1, SymbolicAWEModels2.jl 7e2a336-dirty, SymbolicAWEModels.jl 492d79b4, AMD Ryzen 7 7840U w/ Radeon  780M Graphics

Simulated time 5 s with 100 samples, one thread on core 2

| kites | package | solver or backend | tolerance | steps | rejected | setup [s] | first run [s] | best of 10 runs [ms] | circulation [ms] | rest [ms] | per step [µs] | max. error [m] |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2plate | SymbolicAWEModels.jl | kernel | 0.0001 | 6694 | 474 | 16.6 | 0.36 | 172.24 | 22.91 | 149.32 | 22.31 | 0.006 |
| 2plate | SymbolicAWEModels2.jl | FBDF | 0.00025 | 5119 | 295 | 12.6 | 3.03 | 110.27 | 20.67 | 89.59 | 17.5 | 0.00585 |
| 2plate | SymbolicAWEModels2.jl | FBDF_schur | 0.00025 | 5075 | 295 | 12.7 | 2.96 | 74.3 | 20.76 | 53.55 | 10.55 | 0.00617 |
| 2plate | SymbolicAWEModels2.jl | DNordsieckBDF_schur | 0.00021 | 3690 | 70 | 11.7 | 2.43 | 44.37 | 20.56 | 23.81 | 6.45 | 0.00601 |
| 2plate | SymbolicAWEModels2.jl | Rodas5P_schur | 0.0005 | 518 | 173 | 12.8 | 3.19 | 59.34 | 21.1 | 38.24 | 73.83 | 0.00592 |
| v3 | SymbolicAWEModels.jl | kernel | 0.0001 | 5952 | 594 | 25.8 | 1.65 | 1486.83 | 345.75 | 1141.07 | 191.71 | 0.00478 |
| v3 | SymbolicAWEModels2.jl | FBDF | 3.0e-5 | 7463 | 757 | 14.1 | 3.97 | 1107.56 | 318.27 | 789.29 | 105.76 | 0.0047 |
| v3 | SymbolicAWEModels2.jl | FBDF_schur | 1.3e-5 | 8740 | 946 | 13.7 | 3.52 | 834.96 | 319.19 | 515.76 | 59.01 | 0.00461 |
| v3 | SymbolicAWEModels2.jl | DNordsieckBDF_schur | 0.00014 | 5107 | 212 | 12.9 | 2.99 | 667.28 | 312.0 | 355.28 | 69.57 | 0.005 |
| v3 | SymbolicAWEModels2.jl | Rodas5P_schur | 9.3e-5 | 1554 | 333 | 14.1 | 4.24 | 803.93 | 312.21 | 491.72 | 316.42 | 0.00444 |

SymbolicAWEModels.jl uses FBDF. Setup and first run include compilation, but not loading the package. The error is the largest distance of any point, at any sample, from a solution of SymbolicAWEModels2 with a tolerance of at most 1e-9. The first row of each system has the given tolerance. That of the others is adjusted to an error within 10 % of the first one. Several tolerances match, because the error jumps up and down; this is their median.

The computer differs from that of [bench_kite.md](bench_kite.md), so do not compare the times with those there. The V3 kite is
that of V3Kite.jl#87 (commit 801efcf), which has the file format of SymbolicAWEModels.jl 0.20. The time per step is without the
circulation.

The setup and the first run are from before a kite with panels was added to the precompile workload. With it, they take 3.3 s
together for `2plate`, and 9.1 s for `v3`, with `DNordsieckBDF_schur`.

## The same results as SymbolicAWEModels.jl

Largest distance of any point between SymbolicAWEModels.jl at a tolerance of 1e-8 and an accurate solution of this package, with
`Rodas5P_schur` at 1e-10 for `2plate` and 1e-9 for `v3`:

| kite | moved in 1 s [m] | after 0.25 s [m] | after 0.5 s [m] | after 0.75 s [m] | after 1 s [m] |
|---|---:|---:|---:|---:|---:|
| 2plate | 1.5 | 1.7e-7 | 2.0e-7 | 1.7e-7 | 2.6e-7 |
| v3 | 5.0 | 2.5e-6 | 4.6e-6 | 5.7e-6 | 3.3e-6 |

These differences are as large as those between two solvers of this package at such tolerances. The V3 kite stays stable for the
5 s without `body_frame_damping`.

## The jumps of the forces

The forces jump each time that the circulation is solved. The multistep methods do not restart then, and their errors still
fall with the tolerance. Largest error in 5 s [m], each the median of five tolerances around the given one:

| kite | solver | 1e-3 | 1e-4 | 1e-5 | 1e-6 |
|---|---|---:|---:|---:|---:|
| 2plate | DNordsieckBDF_schur | 0.045 | 0.013 | 0.0053 | 0.00064 |
| 2plate | FBDF_schur | 0.01 | 0.0049 | 0.001 | 0.00036 |
| 2plate | FBDF_schur, restarted | 0.025 | 0.0028 | 0.00043 | 0.00015 |
| 2plate | Rodas5P_schur | 0.029 | 0.0013 | 0.00023 | 3.7e-5 |
| v3 | DNordsieckBDF_schur | 0.048 | 0.0059 | 0.00079 | 0.00014 |
| v3 | FBDF_schur | 0.041 | 0.0044 | 0.00035 | 8.2e-5 |
| v3 | FBDF_schur, restarted | 0.3 | 0.15 | 0.044 | 0.0051 |
| v3 | Rodas5P_schur | 0.036 | 0.005 | 0.00032 | 1.0e-5 |

A restart after each solve makes the errors for `v3` 7 to 130 times larger. For `2plate` it helps a little at the small
tolerances. So there is no restart. `DNordsieckBDF_schur` was not tested with one.

## The panels in the Jacobian

One evaluation of the Jacobian for `v3` takes about 140 µs, of which the 72 panels take 85 µs, or 1.2 µs each. Together with
the number of evaluations at about the tolerances of the first table, this gives their part of the whole time:

| solver | evaluations in 5 s | panels [ms] | part of the time |
|---|---:|---:|---:|
| DNordsieckBDF_schur | 540 | 46 | 7 % |
| FBDF_schur | 375 | 32 | 4 % |
| Rodas5P_schur | 1550 | 132 | 16 % |

They are not calculated with SIMD (`Lanes`): it would save only a part of this, so at most a few percent with the fastest
solver. The circulation is the larger part of the time.

## Systems without panels

The four-point kite with plates and the saddle form take the same number of steps as before `ContinuousAero` was added (commit
8bd4191). Best time of two series, of 60 runs each for the kites at a tolerance of 1e-4, and of 20 runs each for the saddle
form with 4110 states, `PROBLEM=bench`:

| system | solver | before [ms] | now [ms] | change |
|---|---|---:|---:|---:|
| kps4x6 | FBDF_schur | 10.98 | 11.01 | +0.3 % |
| kps4x6 | DNordsieckBDF_schur | 10.24 | 10.34 | +0.9 % |
| kps4x6 | Rodas5P_schur | 9.60 | 9.68 | +0.9 % |
| kps4x50 | FBDF_schur | 71.36 | 72.13 | +1.1 % |
| kps4x50 | DNordsieckBDF_schur | 71.59 | 72.67 | +1.5 % |
| kps4x50 | Rodas5P_schur | 58.81 | 59.18 | +0.6 % |
| saddle form, grid 20 | FBDF_schur | 21.95 | 22.08 | +0.6 % |
| saddle form, grid 20 | DNordsieckBDF_schur | 15.65 | 15.69 | +0.3 % |
| saddle form, grid 20 | Rodas5P_schur | 31.00 | 30.79 | -0.7 % |

From one series to the other, the best times differ by up to 2.6 %. The kites are always a bit slower now, so about 1 % may be real.
For the saddle form with 78 states, the times differ by at most 0.02 ms, of 0.2 to 0.4 ms.
