# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Run each file test_*.jl in a process of its own, several at the same time:
#
#     julia --project test/runtests.jl [--jobs=N] [--list] [names of tests, such as test_wind]
#
# New test files are found by their name. They must not depend on each other or write to the
# folders of the repository.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using ParallelTestRunner, ComposableAWEModels

# find_tests also finds helper files, such as saddle_setup.jl
testsuite = filter(test -> startswith(test.first, "test_"), find_tests(@__DIR__))
runtests(ComposableAWEModels, ARGS; testsuite)
nothing
