# Benchmark of kites with ContinuousAero

Made with `examples/bench_continuous_aero.jl`: kites with panels that are solved with VortexStepMethod.jl, flying for 5 s with a
braked winch and without steering. `2plate` is the kite with two plates of the tests, with 10 panels, and `v3` the V3 kite of
V3Kite.jl on 250 m of tether, with 72 panels. The circulation is solved after each sample, every 0.05 s of simulated time, and
the forces of the panels follow the motion of the kite in between. In this first table, the points have no `body_frame_damping`,
in both packages; for kites with it, see [below](#with-body_frame_damping).

At equal errors, `DNordsieckBDF_schur` is the fastest solver: 3.9 times faster than the kernel backend of SymbolicAWEModels.jl
for `2plate`, and 2.2 times for `v3`. `FBDF_schur`, the same method as there, is 2.3 and 1.8 times faster, and `Rodas5P_schur`
2.9 and 1.8 times. Both packages need nearly the same time to solve the circulation, with the same code. Without that, the
factors of `DNordsieckBDF_schur` are 6.3 and 3.2. For `v3`, the circulation takes 47 % of its time, about 3.1 ms per solve.

Kites: Julia 1.14.0-rc1, ComposableAWEModels.jl 7e2a336-dirty, SymbolicAWEModels.jl 492d79b4, AMD Ryzen 7 7840U w/ Radeon  780M Graphics

Simulated time 5 s with 100 samples, one thread on core 2

| kites | package | solver or backend | tolerance | steps | rejected | setup [s] | first run [s] | best of 10 runs [ms] | circulation [ms] | rest [ms] | per step [µs] | max. error [m] |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2plate | SymbolicAWEModels.jl | kernel | 0.0001 | 6694 | 474 | 16.6 | 0.36 | 172.24 | 22.91 | 149.32 | 22.31 | 0.006 |
| 2plate | ComposableAWEModels.jl | FBDF | 0.00025 | 5119 | 295 | 12.6 | 3.03 | 110.27 | 20.67 | 89.59 | 17.5 | 0.00585 |
| 2plate | ComposableAWEModels.jl | FBDF_schur | 0.00025 | 5075 | 295 | 12.7 | 2.96 | 74.3 | 20.76 | 53.55 | 10.55 | 0.00617 |
| 2plate | ComposableAWEModels.jl | DNordsieckBDF_schur | 0.00021 | 3690 | 70 | 11.7 | 2.43 | 44.37 | 20.56 | 23.81 | 6.45 | 0.00601 |
| 2plate | ComposableAWEModels.jl | Rodas5P_schur | 0.0005 | 518 | 173 | 12.8 | 3.19 | 59.34 | 21.1 | 38.24 | 73.83 | 0.00592 |
| v3 | SymbolicAWEModels.jl | kernel | 0.0001 | 5952 | 594 | 25.8 | 1.65 | 1486.83 | 345.75 | 1141.07 | 191.71 | 0.00478 |
| v3 | ComposableAWEModels.jl | FBDF | 3.0e-5 | 7463 | 757 | 14.1 | 3.97 | 1107.56 | 318.27 | 789.29 | 105.76 | 0.0047 |
| v3 | ComposableAWEModels.jl | FBDF_schur | 1.3e-5 | 8740 | 946 | 13.7 | 3.52 | 834.96 | 319.19 | 515.76 | 59.01 | 0.00461 |
| v3 | ComposableAWEModels.jl | DNordsieckBDF_schur | 0.00014 | 5107 | 212 | 12.9 | 2.99 | 667.28 | 312.0 | 355.28 | 69.57 | 0.005 |
| v3 | ComposableAWEModels.jl | Rodas5P_schur | 9.3e-5 | 1554 | 333 | 14.1 | 4.24 | 803.93 | 312.21 | 491.72 | 316.42 | 0.00444 |

SymbolicAWEModels.jl uses FBDF. Setup and first run include compilation, but not loading the package. The error is the largest distance of any point, at any sample, from a solution of ComposableAWEModels with a tolerance of at most 1e-9. The first row of each system has the given tolerance. That of the others is adjusted to an error within 10 % of the first one. Several tolerances match, because the error jumps up and down; this is their median.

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

## With body_frame_damping

`2plate_damped` and `v3_damped` have the `body_frame_damping` of their files: 10 1/s for the wing and the steering points of
`2plate`, and 30 1/s for the 37 points of the wing and the bridle of `v3`, on all axes of the wing. `v3_z32` has `[0, 0, 32]`
instead for these 37 points. The origin of the wing and the points of the tether are not damped.

Kites: Julia 1.14.0-rc1, ComposableAWEModels.jl 86d1dad with changes only in the examples, SymbolicAWEModels.jl 492d79b4, AMD
Ryzen 9 7950X. This is not the computer of the first table, so the kites without damping were measured again. The V3 is that in
`test/data/v3_kite`.

| kites | package | solver or backend | tolerance | steps | rejected | setup [s] | first run [s] | best of 10 runs [ms] | circulation [ms] | rest [ms] | per step [µs] | max. error [m] |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2plate | SymbolicAWEModels.jl | kernel | 0.0001 | 6663 | 476 | 13.9 | 0.27 | 146.92 | 19.07 | 127.85 | 19.19 | 0.00582 |
| 2plate | ComposableAWEModels.jl | FBDF | 0.00019 | 5575 | 363 | 3.1 | 0.72 | 97.54 | 17.88 | 79.66 | 14.29 | 0.00614 |
| 2plate | ComposableAWEModels.jl | FBDF_schur | 0.00025 | 5075 | 295 | 3.1 | 0.71 | 62.85 | 17.24 | 45.61 | 8.99 | 0.00617 |
| 2plate | ComposableAWEModels.jl | DNordsieckBDF_schur | 2.6e-5 | 4980 | 150 | 2.3 | 0.13 | 45.02 | 17.38 | 27.64 | 5.55 | 0.0053 |
| 2plate | ComposableAWEModels.jl | Rodas5P_schur | 0.0005 | 518 | 173 | 3.2 | 0.91 | 50.05 | 17.51 | 32.54 | 62.83 | 0.00592 |
| 2plate_damped | SymbolicAWEModels.jl | kernel | 0.0001 | 4416 | 324 | 13.5 | 0.25 | 122.76 | 18.7 | 104.06 | 23.56 | 0.00826 |
| 2plate_damped | ComposableAWEModels.jl | FBDF | 0.00011 | 4298 | 324 | 5.1 | 2.61 | 88.65 | 16.11 | 72.54 | 16.88 | 0.00744 |
| 2plate_damped | ComposableAWEModels.jl | FBDF_schur | 9.3e-5 | 4429 | 318 | 5.1 | 2.6 | 63.56 | 15.9 | 47.66 | 10.76 | 0.00871 |
| 2plate_damped | ComposableAWEModels.jl | DNordsieckBDF_schur | 4.0e-5 | 3705 | 59 | 4.2 | 2.09 | 37.51 | 16.14 | 21.36 | 5.77 | 0.00825 |
| 2plate_damped | ComposableAWEModels.jl | Rodas5P_schur | 0.00019 | 378 | 99 | 5.2 | 2.75 | 43.14 | 16.03 | 27.11 | 71.72 | 0.00896 |
| v3 | SymbolicAWEModels.jl | kernel | 0.0001 | 5974 | 589 | 21.5 | 1.44 | 1272.06 | 290.87 | 981.19 | 164.24 | 0.00287 |
| v3 | ComposableAWEModels.jl | FBDF | 7.0e-5 | 6293 | 617 | 6.9 | 1.52 | 873.13 | 281.46 | 591.67 | 94.02 | 0.00313 |
| v3 | ComposableAWEModels.jl | FBDF_schur | 2.3e-5 | 7836 | 813 | 6.9 | 1.28 | 663.91 | 271.1 | 392.81 | 50.13 | 0.00304 |
| v3 | ComposableAWEModels.jl | DNordsieckBDF_schur | 4.0e-5 | 6896 | 272 | 6.2 | 0.66 | 588.09 | 264.99 | 323.1 | 46.85 | 0.00308 |
| v3 | ComposableAWEModels.jl | Rodas5P_schur | 6.2e-5 | 1696 | 369 | 7.1 | 1.55 | 720.72 | 278.5 | 442.22 | 260.74 | 0.003 |
| v3_damped | SymbolicAWEModels.jl | kernel | 0.0001 | 2096 | 210 | 23.4 | 0.66 | 525.57 | 247.33 | 278.25 | 132.75 | 0.00116 |
| v3_damped | ComposableAWEModels.jl | FBDF | 9.3e-5 | 2116 | 197 | 8.8 | 3.03 | 426.85 | 227.82 | 199.03 | 94.06 | 0.00119 |
| v3_damped | ComposableAWEModels.jl | FBDF_schur | 8.1e-5 | 2207 | 232 | 8.8 | 2.88 | 330.41 | 228.05 | 102.36 | 46.38 | 0.00124 |
| v3_damped | ComposableAWEModels.jl | DNordsieckBDF_schur | 2.0e-5 | 3501 | 188 | 8.0 | 2.32 | 333.99 | 226.56 | 107.43 | 30.69 | 0.00108 |
| v3_damped | ComposableAWEModels.jl | Rodas5P_schur | 0.00011 | 369 | 204 | 8.9 | 3.07 | 346.58 | 224.01 | 122.57 | 332.17 | 0.00117 |
| v3_z32 | SymbolicAWEModels.jl | kernel | 0.0001 | 2304 | 203 | 23.5 | 0.71 | 572.26 | 245.65 | 326.61 | 141.76 | 0.0034 |
| v3_z32 | ComposableAWEModels.jl | FBDF | 0.00011 | 2272 | 194 | 8.8 | 3.11 | 443.65 | 224.67 | 218.98 | 96.38 | 0.00312 |
| v3_z32 | ComposableAWEModels.jl | FBDF_schur | 0.00011 | 2262 | 190 | 8.8 | 2.99 | 343.96 | 227.65 | 116.31 | 51.42 | 0.00337 |
| v3_z32 | ComposableAWEModels.jl | DNordsieckBDF_schur | 5.3e-5 | 2713 | 100 | 8.1 | 2.35 | 328.76 | 225.99 | 102.76 | 37.88 | 0.00352 |
| v3_z32 | ComposableAWEModels.jl | Rodas5P_schur | failed | | | | | | | | | |

With damping, the solvers need fewer steps, so both packages are faster. At equal errors, the fastest solver of this package
in the table is 3.3 times faster than the kernel backend of the original for `2plate_damped`, 1.6 times for `v3_damped` and 1.7
times for `v3_z32`. For the V3, two thirds of the time are for the circulation, which takes about as long in both packages. Without
it, `DNordsieckBDF_schur` is 4.9, 2.6 and 3.2 times faster. For `v3_damped`, `FBDF_schur` is as fast.

`v3_z32` was measured again with commit f2ec7b0, on the same computer, with a tolerance of 1e-4 for all solvers, best of 20 runs:

| package | solver or backend | steps | time [ms] | circulation [ms] | times real time | max. error [mm] |
|---|---|---:|---:|---:|---:|---:|
| SymbolicAWEModels.jl | kernel | 2304 | 579.4 | 245.4 | 8.6 | 3.4 |
| ComposableAWEModels.jl | DNordsieckBDF_schur | 2198 | 315.0 | 224.0 | 15.9 | 3.4 |
| ComposableAWEModels.jl | FBDF_schur | 2283 | 340.0 | 225.9 | 14.7 | 2.9 |
| ComposableAWEModels.jl | Rodas5P_schur | 418 | 350.5 | 222.1 | 14.3 | 0.42 |

With the equal tolerance, the errors of `DNordsieckBDF_schur` and of the original are equal too, and it is 1.8 times faster.

For `v3_z32`, no tolerance was found with which `Rodas5P_schur` has an error within 10 % of the 3.4 mm of the original. At a
tolerance of 1e-3, it is the fastest solver for this kite, 1.9 times faster than the original, with a smaller error. At fixed
tolerances, best of 5 runs:

| tolerance | steps | time [ms] | max. error [mm] |
|---:|---:|---:|---:|
| 1e-3 | 283 | 309 | 2.2 |
| 3e-4 | 332 | 323 | 0.54 |
| 1e-4 | 418 | 351 | 0.42 |
| 3e-5 | 587 | 408 | 0.31 |
| 1e-5 | 873 | 523 | 0.023 |

Largest distance of any point between SymbolicAWEModels.jl at a tolerance of 1e-8 and `Rodas5P_schur` at 1e-9:

| kite | after 0.25 s [m] | after 0.5 s [m] | after 1 s [m] | after 2 s [m] | after 5 s [m] |
|---|---:|---:|---:|---:|---:|
| 2plate_damped | 6.9e-8 | 6.3e-8 | 8.4e-8 | 1.3e-7 | 5.3e-6 |
| v3_damped | 6.7e-7 | 1.6e-7 | 1.4e-7 | 6.0e-7 | 3.0e-6 |

Systems without damping take the same number of steps as before it was added (commit 3c79997), and are not slower. Best time of
two series on the Ryzen 9 7950X, of 60 runs each for the kites with plates, 30 for `2plate` and 20 for the saddle form with 4110
states, `PROBLEM=bench`; the kites have a tolerance of 1e-4:

| system | solver | before [ms] | now [ms] | change |
|---|---|---:|---:|---:|
| kps4x6 | FBDF_schur | 9.68 | 9.61 | -0.7 % |
| kps4x6 | DNordsieckBDF_schur | 9.17 | 9.12 | -0.6 % |
| kps4x6 | Rodas5P_schur | 8.62 | 8.53 | -1.0 % |
| kps4x50 | FBDF_schur | 63.13 | 62.76 | -0.6 % |
| kps4x50 | DNordsieckBDF_schur | 64.17 | 63.84 | -0.5 % |
| kps4x50 | Rodas5P_schur | 52.10 | 51.82 | -0.5 % |
| 2plate | FBDF_schur | 74.09 | 73.65 | -0.6 % |
| 2plate | DNordsieckBDF_schur | 39.36 | 38.83 | -1.3 % |
| 2plate | Rodas5P_schur | 65.91 | 65.33 | -0.9 % |
| saddle form, grid 20 | FBDF_schur | 18.85 | 18.82 | -0.2 % |
| saddle form, grid 20 | DNordsieckBDF_schur | 13.53 | 13.48 | -0.4 % |
| saddle form, grid 20 | Rodas5P_schur | 26.17 | 25.67 | -1.9 % |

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
