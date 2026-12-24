# Rodas5P: the CasADi driver and this package

This page compares the two implementations of Rodas5P that the benchmark in
[bench_all_rodas5p.md](bench_all_rodas5p.md) uses, and explains the difference in speed.

- **CasADi:** a C driver written by hand, [driver.c](../casadi/symawe_casadi/driver.c). CasADi generates only the
  kernels for the forces of a spring and their derivatives.
- **This package:** `Rodas5P` of OrdinaryDiffEqRosenbrock 2.9.3, chosen in [simulate.jl](../src/simulate.jl).

At first, at the same tolerance and with the same number of steps, this package needed 2.7 times as long as the C driver with
`rodas5p`, and 2.0 times as long with `rodas5p_schur`. The default step size controller adds more steps, but these also
make the result more accurate. After the [improvements](#improvements), `rodas5p_schur` is faster
than the C driver: it takes 185 ms, against 249 ms.

The effect of each change on the time of a simulation, for the problem of the benchmark, at a max. error between 0.0004 m
and 0.0005 m:

| change | before [ms] | after [ms] | saved [ms] | saved [%] |
|---|---:|---:|---:|---:|
| `rodas5p_schur` instead of `rodas5p` | 980 | 687 | 293 | 30 |
| `resume_dt_after_tstop = true` | 687 | 619 | 68 | 10 |
| SIMD for the Jacobian, and inlined vector operations for the forces | 614 | 467 | 147 | 24 |
| I controller, with a tolerance of 8e-5 instead of 1.2e-4 | 457 | 380 | 77 | 17 |
| LU with 3 × 3 blocks instead of KLU | 380 | 185 | 195 | 51 |
| **All changes** | **980** | **185** | **795** | **81** |

The times are from the measurements below, which were not all done in the same session. So the time before a change can
differ from the time after the previous one, and the savings do not add up exactly to the total.

## Old and new implementation

Rodas5P of this package before all changes (`rodas5p`, with KLU on the whole matrix) and after them (`rodas5p_schur`,
with 3 × 3 blocks), for the problem of the benchmark:

| | calls per step | old | new | old / new | SIMD in the new one |
|---|---:|---:|---:|---:|---|
| Right-hand side [µs] | 8 | 7.4 | 5.6 | 1.3 | no |
| Jacobian [µs] | 1 | 143 | 46 | 3.1 | yes, four springs at once |
| Factorization [µs] | 1 | 185 | 14.5 | 12.8 | yes, columns of the blocks |
| Solve [µs] | 8 | 15 | 3.6 | 4.2 | yes, columns of the blocks |
| Sum of these calls per accepted step [µs] | | 507 | 134 | 3.8 | |
| Tolerance | | 1.2e-4 | 8e-5 | | |
| Accepted steps | | 1655 | 1111 | 1.5 | |
| Rejected steps | | 6 | 97 | | |
| Best of 3 runs [ms] | | 980 | 185 | 5.3 | |
| Max. error [m] | | 0.00040 | 0.00047 | | |

The times in µs are per call, except for the sum. The tolerances differ so that the errors are similar. "No" means that
the code does not use SIMD explicitly; the compiler may still do so.

## Differences

The method is the same: the coefficients `A` and `C` are identical, and so are gamma and the error estimate.

| | CasADi driver | this package |
|---|---|---|
| Step size controller | I: `0.9 * err^(-1/5)`, growth of at most 6 | the same since this comparison, see [Improvements](#improvements); before, PI: exponents 7/50 and 2/25, growth of at most 10 |
| Before a sample time | splits the rest in two if the step would pass its middle | shortens the last step |
| After a shortened step | keeps the earlier, larger step size | the same since this comparison, see [Improvements](#improvements); before, it continued from the short step |
| After a rejected step | reuses the Jacobian and the first rate | reuses only the Jacobian |
| Jacobian | generated C code, several springs at once (SIMD) | ForwardDiff; spring by spring when measured, now also several springs at once |
| Linear solver | LU with 3 × 3 blocks in a fixed order, pivoting only inside larger blocks | KLU with pivoting, on the whole matrix or on its Schur complement (`_schur`) |

## Time per call

These are the times before the [improvements](#improvements).

An accepted step needs one Jacobian, one factorization, eight solves and eight evaluations of the right-hand side.

| | calls per step | CasADi driver [µs] | KLU [µs] | Schur complement [µs] |
|---|---:|---:|---:|---:|
| Right-hand side | 8 | 6.9 | 7.4 | 7.4 |
| Jacobian | 1 | 39 | 143 | 143 |
| Factorization | 1 | 48 | 185 | 113 |
| Solve | 8 | 13 | 15 | 11 |

The Jacobian and the factorization cause most of the difference. The times of the driver are averages over a simulation
and include some overhead of the timers. Those of this package are the best of 300 single calls.

## Steps, time and error

"I controller" is that of the driver: `PIController` with `beta1 = 1/5`, `beta2 = 0` and `qmax = 6`. "Resume" is the
option `resume_dt_after_tstop = true` of `simulate`: after a step that was shortened to end at a sample, the solver goes
on with the earlier step size. It was off by default when these results were measured; now it is on for Rodas5P.

| solver | tolerance | options | steps | rejected | best of 3 runs [ms] | max. error [m] |
|---|---:|---|---:|---:|---:|---:|
| CasADi | 8e-5 | | 1148 | 54 | 259 | 0.00044 |
| `rodas5p` | 8e-5 | | 1815 | 6 | 1063 | 0.00027 |
| `rodas5p` | 8e-5 | I controller | 1149 | 71 | 690 | |
| `rodas5p` | 8e-5 | resume | 1582 | 7 | 921 | 0.00028 |
| `rodas5p` | 8e-5 | I controller, resume | 1111 | 97 | 703 | 0.00047 |
| `rodas5p_schur` | 8e-5 | | 1846 | 6 | 790 | 0.00027 |
| `rodas5p_schur` | 8e-5 | I controller | 1145 | 70 | 507 | 0.00047 |
| `rodas5p` | 1.2e-4 | | 1655 | 6 | 980 | 0.00040 |
| `rodas5p` | 1.2e-4 | resume | 1438 | 6 | 832 | 0.00040 |
| `rodas5p_schur` | 1.2e-4 | | 1608 | 6 | 687 | 0.00040 |
| `rodas5p_schur` | 1.2e-4 | resume | 1438 | 6 | 619 | 0.00040 |

An empty error was not measured. That of CasADi is from [bench_all_rodas5p.md](bench_all_rodas5p.md).

- **The controller explains the number of steps.** With the I controller, this package needs as many steps as the driver,
  and its error is about the same.
- **The PI controller is not worse.** It needs more steps at the same tolerance, but its error is smaller. So the
  benchmark compares the two at a similar error, with a tolerance of 1.2e-4 for this package and 8e-5 for CasADi.
- **Resume saves steps without a larger error:** 13 % fewer with `rodas5p` at 1.2e-4, and 11 % fewer with
  `rodas5p_schur`.

## Improvements

Done since these measurements:

1. `simulate` sets `resume_dt_after_tstop = true` for Rodas5P. Pass `resume_dt_after_tstop = false` for the old
   behavior. The other solvers are unchanged, and were not tested with it.
2. The README recommends `rodas5p_schur` instead of `rodas5p`. With both changes, the time at 1.2e-4 falls from 980 ms
   to 619 ms.

The effect of resume on other problems with grid size 10. The results of `rodas5p` and `rodas5p_schur` agree, except
that `rodas5p` needs 2249 steps with Dyneema and wind without resume. "Soft" are the springs of the mesh file, without
pre-stretch; the wind is that of the examples, with `v_wind = 10`:

| springs | wind | tolerance | steps without / with resume | max. error without / with resume [m] |
|---|---|---:|---:|---:|
| soft | no | 0.015 | 399 / 386 | 0.00077 / 0.00077 |
| soft | yes | 0.015 | 670 / 590 | 0.00084 / 0.00077 |
| Dyneema | yes | 1.2e-4 | 2300 / 1892 | 0.00022 / 0.00045 |

With Dyneema and wind, the error at the same tolerance is twice as large, about that without wind.

3. The Jacobian is calculated for four springs at once (SIMD), still with ForwardDiff, see
   [lanes.jl](../src/lanes.jl). In a prototype, the derivatives of all springs, without the assembly, took 113 µs
   before, 61 µs with all vector operations inlined, and 25 µs with SIMD as well. Eight springs at once were not faster.

The effect of the third change, for the problem of the benchmark, with resume in both cases:

| | before | after |
|---|---:|---:|
| Jacobian [µs] | 132 | 46 |
| Right-hand side [µs] | 7.4 | 5.6 |
| `rodas5p`, 1.2e-4 [ms] | 831 | 688 |
| `rodas5p_schur`, 1.2e-4 [ms] | 614 | 467 |
| `dnordsieckbdf_schur`, 1e-5 [ms] | 189 | 176 |
| `fbdf_schur`, 1e-5 [ms] | 406 | 366 |

With these three changes, `bench_all` measured 457 ms for `rodas5p_schur` at 1.2e-4, against 246 ms for CasADi.
Before, `rodas5p` took 919 ms.

4. `simulate` uses the I controller of the driver for Rodas5P. Pass `controller = nothing` for the PI controller.

The I controller needs fewer steps, but its error at the same tolerance is larger, so choose a smaller tolerance. The
results of `rodas5p_schur` with all other changes, grid size 10. The times are from simulations that ran at the same
time on other cores:

| springs | wind | controller | tolerance | steps | best of 3 runs [ms] | max. error [m] |
|---|---|---|---:|---:|---:|---:|
| Dyneema | no | PI | 1.2e-4 | 1438 | 481 | 0.00040 |
| Dyneema | no | I | 8e-5 | 1111 | 388 | 0.00047 |
| Dyneema | yes | PI | 1.2e-4 | 1892 | 595 | 0.00045 |
| Dyneema | yes | I | 8e-5 | 1213 | 400 | 0.00040 |
| soft | no | PI | 0.015 | 386 | 124 | 0.00077 |
| soft | no | I | 0.015 | 181 | 62 | 0.017 |
| soft | no | I | 0.001 | 372 | 132 | 0.00074 |

- With Dyneema, the I controller takes 19 % less time at a similar error, and 33 % less with wind.
- With the soft springs it has no advantage: at a similar error, it takes about as long.

With all four changes, `bench_all` measured 380 ms for `rodas5p_schur` at 8e-5, with an error of 0.00047 m, against
254 ms for CasADi in the same run.

## The factorization

With these four changes, `rodas5p_schur` did almost the same work as the driver: 1208 attempted steps, against 1202. But
each attempt took 302 µs, against 204 µs:

| per attempted step | `rodas5p_schur` [µs] | CasADi driver [µs] |
|---|---:|---:|
| Factorization | 102 | 42 |
| Jacobian | 40 | 25 |
| 8 evaluations of the right-hand side | 41 | 48 |
| 8 solves | 82 | 94 |
| Rest, such as the sums of the stages and the step size control | 37 | 17 |

The parts of the driver include some overhead of the timers, so their sum is more than 204 µs. Those of this package are
the best of 2000 single calls, and its rest is the difference to the total. A rejected step needs no new Jacobian, so
its time per attempt is less than per call.

**The factorization caused most of the difference.** KLU itself took 90 of the 102 µs, the Schur complement the rest:

- KLU is a solver for any sparse matrix. It handles each number separately, found through an index, without SIMD. The
  Schur complement halves the size of the matrix, but does not change this.
- The driver uses that each node has three coordinates. It factors dense blocks of 3 × 3 numbers, in an order that is
  planned once. This needs far fewer indices, and a row of a block fits into one SIMD register.

So the solvers with `_schur` now use their own LU with 3 × 3 blocks for the Schur complement,
[schur_lu.jl](../src/schur_lu.jl), instead of KLU:

| | with KLU | with 3 × 3 blocks |
|---|---:|---:|
| Factorization, grid size 10 [µs] | 109 | 14.5 |
| Solve, grid size 10 [µs] | 10.6 | 3.6 |
| Factorization, grid size 20 [µs] | 1530 | 191 |
| Solve, grid size 20 [µs] | 83 | 28 |

Results of `bench_all` for the problem of the benchmark, before and after this change, see also
[bench_all_simd.md](bench_all_simd.md):

| solver | tolerance | before [ms] | after [ms] | max. error after [m] |
|---|---:|---:|---:|---:|
| `rodas5p_schur` | 8e-5 | 380 | 185 | 0.00047 |
| `dnordsieckbdf_schur` | 1e-5 | 180 | 104 | 0.00048 |
| CasADi | 8e-5 | | 249 | 0.00044 |

### Why `rodas5p_schur` is now faster than the driver

The number of attempted steps is still about the same, but each takes 148 µs, against 204 µs:

| per attempted step | `rodas5p_schur`, KLU [µs] | `rodas5p_schur`, 3 × 3 blocks [µs] | CasADi driver [µs] |
|---|---:|---:|---:|
| 8 solves | 82 | 29 | 94 |
| Factorization | 102 | 15 | 42 |
| Jacobian | 40 | 39 | 25 |
| 8 evaluations of the right-hand side | 41 | 42 | 48 |
| Rest | 37 | 24 | 17 |

As above, the parts of the driver include some overhead of the timers. The solves save the most time, because each step
needs eight of them. The driver is still faster at the Jacobian. Both use blocks of 3 × 3 numbers, but there are two
differences:

- **Half the nodes.** The Schur complement uses that a position changes only with its own velocity: the positions are
  eliminated with simple divisions, and 145 nodes remain. The driver treats positions and velocities alike, as 290 nodes
  with full blocks. So a solve goes through 2594 blocks in the driver, and through about 2300 here.
- **Code for one block size.** The number of blocks alone does not explain the difference: a factorization needs 5515
  products of blocks here and 6172 in the driver, but takes a third of the time. The likely reason is that `SchurLU` is
  compiled for blocks of 3 × 3 numbers only, while the driver checks the size of each block at run time. This was not
  measured separately.

`rodas5p` of this package still uses KLU on the whole matrix, which is twice the size. It took 547 ms at 8e-5.

### Stability

This LU does not exchange blocks for stability, like that of the driver. Its residuals were about as small as those of
KLU, at most 5 times as large, for step sizes from 0.1 ms to 50 ms and grid sizes up to 20.

## Conditions

Julia 1.14.0-rc1, SymbolicAWEModels2 2c33298 (the factorization: 6c38172 and later, with mains power), AMD Ryzen 7 7840U, one thread on core 2. The problem is that of the
benchmark: grid 10 (870 states), pre-stretched springs of Dyneema, no wind, 5 s with 100 samples. The max. error is the
largest distance of any node, at any sample, from a solution with `rodas5p_schur` and a tolerance of 1e-8.
