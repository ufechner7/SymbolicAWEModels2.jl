# Profile of the KernelBackend of SymbolicAWEModels.jl

Which of the changes that made this package faster (its PR #1) would also help
[SymbolicAWEModels.jl](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl)? To answer this, a simulation step of a real
kite, the TU Delft V3 kite of V3Kite.jl, was profiled with the `KernelBackend`.

**Result:** the Jacobian is the largest cost for the beam wing. For the particle wing, the Jacobian, the right-hand side and
the linear solver need about the same time. So the LU with 3 × 3 blocks, which helped most in this
package, would save roughly 13 to 20 % there at most.

The `MonolithBackend` was not profiled. It uses a dense Jacobian from finite differences, so the changes to the sparse
Jacobian and its factorization do not apply to it.

## Time of a step

One step is 50 ms of simulated time. The kite flies with slow sinusoidal steering: an amplitude of 5 % and a period of 10 s.
Both cases use FBDF with KLU, tolerances of 0.01, and the analytical Jacobian.

| | particle wing | beam wing |
|---|---:|---:|
| Project of V3Kite.jl | `system_psm.yaml` | `system_beam.yaml` |
| States | 272 | 622 |
| Points / segments / pulleys | 44 / 95 / 6 | 220 / 366 / 20 |
| Stored entries of the Jacobian | 7549 (10 %) | 24866 (6 %) |
| Aerodynamics (VSM) | every 5th step | every step |
| **Time per step [ms]** | **8.9** | **76** |

Shares of this time:

| part | particle wing [%] | beam wing [%] |
|---|---:|---:|
| Jacobian | 31.5 | 41.4 |
| Right-hand side | 23.9 | 13.1 |
| KLU: factorization | 16.0 | 12.0 |
| KLU: solve | 6.7 | 4.2 |
| Rest of LinearSolve | 3.9 | 3.1 |
| Aerodynamics (VSM) | 7.7 | 22.6 |
| Copying the parameters to the solver | 5.5 | 1.9 |
| Rest | 4.8 | 1.7 |

Work per step:

| | particle wing | beam wing |
|---|---:|---:|
| Accepted / rejected solver steps | 10.8 / 1.5 | 9.8 / 0.8 |
| Evaluations of the right-hand side | 76 | 106 |
| Jacobians | 2.7 | 4.2 |
| Factorizations | 11.3 | 15.9 |

Best times of single calls:

| | particle wing [µs] | beam wing [µs] |
|---|---:|---:|
| Right-hand side | 21 | 65 |
| Jacobian | 671 | 5343 |

## The parts of the Jacobian

The analytical Jacobian differentiates each component with ForwardDiff, and then combines the results through the
connections of the components:

| part | particle wing [%] | beam wing [%] |
|---|---:|---:|
| Derivatives of the components (`fill_blocks!`) | 28 | 31 |
| Sweep through the components (`settle_outputs!`) | 53 | 56 |
| Rows of the final matrix (`compose_derivatives!`) | 13 | 8 |
| Right-hand side and rest | 6 | 5 |

Nearly all of the sweep is in `gather_blocks!` (26 % and 29 %) and `block_product!` (26 % in both cases).

The project of the particle wing sets `analytic_jacobian: false`, which uses ForwardDiff on the whole right-hand side with a
colored sparse pattern. This took 8.1 ms per step, against 8.9 ms with the analytical Jacobian. A second
run with the analytical Jacobian took 6.8 ms, so these runs do not show which of the two is faster.

## Which changes would help

| change | for SymbolicAWEModels.jl | status |
|---|---|---|
| Faster sweep of the Jacobian, for example without the structural zeros | the largest part of the Jacobian in both cases | an idea, not tried; not a change of this package |
| SIMD for the Jacobian | helps only `fill_blocks!`, about 13 % of a step with the beam wing | needs generated kernels without branches |
| LU with 3 × 3 blocks | saves at most about 18 to 21 % (particle wing) or 13 % (beam wing) | see below |
| `DNordsieckBDF` | could reduce the work of the solver | not tried |
| `resume_dt_after_tstop = true` | could reduce the number of solver steps, because `next_step!` stops at each sample | tested here only with Rodas5P, not with FBDF |
| I controller | none: it is for Rodas5P, which SymbolicAWEModels.jl does not offer | |
| `keep_stored_zeros!` | none: no sample was in the symbolic analysis of KLU | |

**The estimate for the LU with 3 × 3 blocks** assumes the same speedup as in this package at grid size 10: 7.5 times for the
factorization and 2.9 times for the solve, see [rodas5p_comparison.md](../rodas5p_comparison.md#the-factorization). It is an
upper limit, because SymbolicAWEModels.jl differs in two ways:

- It stores the states for each component, not all positions first and then all velocities, as `SchurLU` expects.
- Pulleys, winches, rotations and the twist of the wing do not have three states each, so they need blocks of other sizes.

## Limits of these results

- The tables of the step are from one run per case, one after the other, on one core of a laptop (AMD Ryzen 7 7840U). The times include the overhead of the
  sampling, so the shares are more reliable than the times.
- A second run with the particle wing took 6.8 ms per step instead of 8.9 ms. The Jacobian had 27 % instead of 32 %, the
  right-hand side 26 % instead of 24 %, and KLU with the rest of LinearSolve 29 % instead of 27 %. So for this wing the
  three are about equally large. The parts of its Jacobian are from this run.
- Measured on 2026-12-24 with Julia 1.13.5, one thread, V3Kite.jl at fd73944 and the registered SymbolicAWEModels.jl 0.20.0. The
  main branch (492d79b4) has changed since in other files of the backend; `jacobian.jl` differs in one line.
- The times of KLU come only from the samples, not from single calls.

## Reproduce

In a checkout of V3Kite.jl that is installed for Julia 1.13, one case at a time, because parallel runs heat the processor and
slow each other down:

```bash
S=../ComposableAWEModels.jl/docs/kernelbackend_profile/profile_step.jl
julia +1.13 -t 1 --project=. $S system_psm.yaml true
julia +1.13 -t 1 --project=. $S system_psm.yaml false
julia +1.13 -t 1 --project=. $S system_beam.yaml default
```

The script works on a copy of the data of V3Kite.jl. It adds files with the model and the settled state to the cache of
V3Kite.jl in `~/.julia/scratchspaces`. The first run with the beam wing takes several minutes.
