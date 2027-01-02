```@meta
CurrentModule = ComposableAWEModels
```

# Internals

These functions and types are not exported and can change at any time. They are listed here for developers.

```@docs
ComposableAWEModels.ComposableAWEModels
```

```@autodocs
Modules = [ComposableAWEModels]
Public = false
```

## Sub-package AWESolvers

The sub-package in `lib/AWESolvers` has the solver [`SchurLU`](@ref) and what else rarely changes, so that it is precompiled
less often.

```@docs
AWESolvers.AWESolvers
AWESolvers.implicit_problem
AWESolvers.set_start_rates!
AWESolvers.keep_stored_zeros!
```
