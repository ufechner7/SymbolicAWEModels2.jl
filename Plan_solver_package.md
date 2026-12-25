# Sub-package for the solver

Goal: a shorter precompilation after a change in `src/`, by moving the code that rarely changes, and what it makes Julia
compile, into a package of its own in this repository. The working name is `AWESolvers`. The API, the results and the speed
of the simulation must not change.

## Status

Steps 1 to 6 are done on the branch `solver-package`; the package is not registered. Results, with Julia 1.14.0-rc1 on a
Ryzen 7 7840U, one process at a time:

- `Pkg.add(url = ...)` and `Pkg.develop` find the sub-package, with Julia 1.13 and 1.14.
- Precompiling after a change in `src/`: 20.6 s instead of 30.7 s. The sub-package: 14.3 s, with an empty cache 16.6 s.
- Setup and first run of KPS4, three times each: 2.5 s in the first session and 1.1 s later, the same as before.
- KPS4: the same 734 steps and the same last position. Best run 13.2 ms, the same as before.
- Step 5: the workload of the main package stays as it is. Without the hanging line, precompiling takes 5 s less, but the
  first run of KPS4 takes 0.9 s longer in each session.

## Why

Precompiling runs a workload (`src/precompile_workload.jl`), which takes most of the time. After each change in `src/`, all of
it runs again, also the part that does not depend on the change: ModelingToolkit (MTK) and `DNordsieckBDF` with `SchurLU`.
Julia saves compiled code with the package that caused its compilation. If a sub-package causes it, a change of the kernels
no longer discards it.

Measured with a prototype, with Julia 1.14.0-rc1 on a Ryzen 7 7840U:

| | now (`68f5fa7`) | with the sub-package |
|---|---:|---:|
| after a change in `src/` [s] | 30.7 | 20.6 |
| the same, with an empty native code cache [s] | 35.3 | 23.2 |
| the sub-package, only after a change of it [s] | - | 16.5 |
| both, for a new installation [s] | 35.3 | 39.7 |
| setup and first run of KPS4, first session [s] | 2.6 | 2.6 |
| setup and first run of KPS4, later sessions [s] | 1.1 | 1.1 |

So this saves about 10 s for each precompilation during development. It does not make a simulation start faster, and a new
installation takes about 4 s longer. One package for each kernel would not help: without the workload, precompiling the whole
package takes only 6 s.

## Design

### What moves

| Code | Now in | Remarks |
|---|---|---|
| `SchurLU` | `schur_lu.jl` | the whole file, unchanged |
| `FixedResidual`, `FixedJacobian`, `implicit_problem`, `set_start_rates!` | `problem.jl` | |
| `keep_stored_zeros!` | `problem.jl` | |

`SchurKLU` stays: only the tests use it. `build_problem`, `build_solver`, `step_controller` and `step_options` stay too,
because they need the kernel or the other solvers. The main package imports what it needs, and still exports `SchurLU`.

### The workload of the sub-package

A chain of masses with a simple kernel of its own, about 80 lines. It takes the same way as `init!` and `next_step!`: an MTK
`System` of two array equations, `ODEProblem`, `implicit_problem`, `init`, steps with and without `add_tstop!`, a change of a
parameter, and a restart with `reinit!`.

**The integrator must have exactly the same type as that of a real model.** Otherwise Julia compiles the solver again, and
nothing is saved, without any error. In the prototype the types are the same for the chain and KPS4. This needs:

- the fixed types of the residual and the Jacobian, which are in the package already,
- the same parameters, in the same order: `wind`, `gravity`, `values`,
- the same options of `init`, also their types.

A test must compare the two types, because a later change of the parameters or options would break this unnoticed.

### Dependencies

The sub-package must load `KiteUtils` and `KiteGeometry`, although it does not use them: KiteUtils loads Arrow, which
invalidates the compiled solver code if it is loaded later. A comment must say so.

### Layout

```
lib/AWESolvers/Project.toml
lib/AWESolvers/src/AWESolvers.jl    # imports, exports
lib/AWESolvers/src/schur_lu.jl
lib/AWESolvers/src/implicit.jl      # the implicit problem and keep_stored_zeros!
lib/AWESolvers/src/workload.jl
```

The root `Project.toml` gets `AWESolvers` in `[deps]`, and its path in `[sources]`. All projects still share one manifest for
each Julia version. The tests stay in `test/`.

## Steps

Each step ends with a passing test suite, and can be a commit of its own.

1. **Check the installation first, because it can stop the plan.** With an almost empty sub-package on a branch:
   - `bin/install` and CI work with Julia 1.13 and 1.14,
   - `Pkg.add(url = ...)` of this repository in an empty environment works, or it is clear that nobody needs it.
     It is not known yet whether Pkg then finds the sub-package through `[sources]`.
2. **Move the code** as in the table above, without changing it. Update both `Manifest-vX.Y.toml.default`: only the new
   package and the project hash, no new versions of other packages.
3. **Add the workload** of the sub-package, and the test that compares the types of the integrators.
4. **Measure** as below, and decide whether to merge.
5. **Shorten the workload of the main package**, if the measurements show that a part of it is now superfluous. Keep the small
   kite: the first run of KPS4 depends on it.
6. **Scripts and documentation:** `bin/jetls` checks the sub-package too, `bin/precompile_time` measures both packages one by
   one, and `CLAUDE.md` and `README.md` describe the layout, the condition for the types, and when the sub-package is
   compiled again.

## Measurements

One process at a time, on a computer that does nothing else, each value at least three times:

- precompilation of the main package after a change of it, and of the sub-package,
- setup and first run of KPS4, in the first and in a later session after precompiling,
- the best of at least 10 runs of KPS4 with `dnordsieckbdf_schur`, the number of steps and the last position.

Merge only if

- the precompilation after a change in `src/` is at least 7 s shorter,
- the first run of KPS4 is not longer,
- the number of steps and the last position are exactly the same, and the best run is not measurably slower.

## Risks

| Risk | Consequence | What to do |
|---|---|---|
| `Pkg.add(url = ...)` does not find the sub-package | The package can only be used from a clone | Step 1 |
| Registration in General | `AWESolvers` must be registered first, with its own version and name, and each release needs the right order | Decide on the name before; until then, no effect |
| The types of the integrators become different | No time saved, and no error | The test of step 3 |
| A new version of KiteUtils or another package invalidates the solver code | The first run gets slower | `bin/precompile_time` does not show it: also measure the first run of KPS4 after updates |
| Changes in `schur_lu.jl` or the implicit problem | Both packages are compiled again, about 40 s instead of 35 s | Accepted: these files change rarely |

## Not part of this plan

- FBDF and Rodas5P: their functions have no fixed type yet, so a sub-package cannot save their compiled code for all models.
- A system image: it must be built again after each update, fixes the versions of the packages, and helps only on the
  computer where it was built.
- A package for each kernel, see above.

## Open questions

1. Are 10 s for each precompilation worth a second package? Within a session, Revise applies most changes without
   precompiling. The alternative without any new code is to switch the workload off while developing: 6 s, but then the first
   simulation of each session compiles much longer.
2. Will the package be registered in General? Then the sub-package needs a name that is fit for it.
