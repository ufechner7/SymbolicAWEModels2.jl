# AWESolvers

Solver components for models of airborne wind energy (AWE) systems that consist of point masses, such as those of
[ComposableAWEModels.jl](https://github.com/ufechner7/ComposableAWEModels.jl). The main part is `SchurLU`, a fast sparse
linear solver for the implicit time integration of such models.

The package is developed in the folder `lib/AWESolvers` of ComposableAWEModels.jl, which installs it as a dependency. You
need to install it yourself only to use the solver in a package or model of your own.

## Installation

Julia 1.13 or 1.14 is required.

```julia
using Pkg
Pkg.add("AWESolvers")
```

## What it provides

| Name | Purpose |
|---|---|
| `SchurLU()` | Linear solver for [LinearSolve.jl](https://github.com/SciML/LinearSolve.jl) |
| `implicit_problem(prob)` | Convert an `ODEProblem` to a `DAEProblem`, as `DNordsieckBDF` of OrdinaryDiffEqBDF.jl needs it. The `ODEProblem` must have in-place functions, an analytic Jacobian and a sparse `jac_prototype` that stores the full diagonal |
| `set_start_rates!(prob)` | Set the rates at the start of such a `DAEProblem` again, after a change of its state or parameters |
| `keep_stored_zeros!(cache)` | Workaround for [LinearSolve.jl issue 1596](https://github.com/SciML/LinearSolve.jl/issues/1596): keep the stored zeros of the matrix of an integrator |

## The solver SchurLU

`SchurLU` eliminates the positions and factors the remaining system, which has half the size, with dense blocks of 3 × 3
numbers. It is not a general sparse solver. The matrix must have the form

```
W = [P Q
     R S]
```

- The unknowns are the positions of all nodes, then their velocities, with three numbers for each node.
- `P` and `Q` are diagonal, and their diagonals are stored.
- `R` and `S` consist of blocks of 3 × 3 numbers, one for each pair of connected nodes. A block is stored completely, also
  its zeros, or not at all, and `R` and `S` have the same blocks.

A matrix with another structure causes an error. There is no pivoting: if a block on the diagonal is singular, the return
code is `Singular`, and an ODE solver can then repeat the step with a smaller step size.

### Example

Two nodes that are connected by a spring:

```julia
using AWESolvers, LinearAlgebra, LinearSolve, SparseArrays

n = 6                                 # two nodes with three coordinates each
γ = 100.0                             # 1 / (step size times a constant of the method)
K = kron([-2.0 1.0; 1.0 -1.0], ones(3, 3)) - 5I   # stiffness, with full blocks
C = kron([-0.2 0.1; 0.1 -0.1], ones(3, 3)) - 1I   # damping, with the same blocks

P = sparse(γ * I, n, n)
Q = sparse(-1.0 * I, n, n)
W = [P Q; sparse(-K) sparse(γ * I - C)]
b = collect(1.0:2n)

sol = solve(LinearProblem(W, b), SchurLU())
W * sol.u ≈ b                         # true
```

To use it for a simulation, pass it to the solver of the differential equations, for example
`FBDF(; linsolve = SchurLU())`.

## Documentation

See the [documentation of ComposableAWEModels.jl](https://ufechner7.github.io/ComposableAWEModels.jl/dev/). Please report
problems in its [issue tracker](https://github.com/ufechner7/ComposableAWEModels.jl/issues).

## Maintainer

Uwe Fechner ([@ufechner7](https://github.com/ufechner7))

## License

LGPL-3.0-only, see [LICENSE](LICENSE).
