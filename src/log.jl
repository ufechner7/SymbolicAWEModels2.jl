# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Write logs in the format of KiteUtils.jl: Arrow files that its `load_log` reads. This file does not
# use the rest of the package, because examples/saddle_form_saw.jl includes it too.

using KiteUtils: Arrow, default_colmeta, log_metadata

# jetls: disable-next=binding/unused/global -- used by examples/saddle_form.jl and test/test_log.jl
"""
    write_log(file, times, states; name, solver, springs, fixed)

Write a log to `file`. `states` has for each of the `times` [s] the positions [m] and the velocities
[m/s] of all nodes, `springs` the pairs of nodes, and `fixed` a Bool per node. The nodes are the
points of the log. The table metadata holds what the format has no place for: "name", "solver",
"springs" (the node numbers of each spring, as "1 2;2 3") and "fixed" (the numbers of the fixed nodes).

It does not use `Logger` and `save_log` of KiteUtils: their types depend on the number of nodes, so
Julia compiles them again for each net, which takes seconds. `load_log` sets the columns that are
missing here to zero.
"""
function write_log(file, times, states; name, solver, springs, fixed)
    rows = length(times)
    column(values) = [Float32[v[c] for v in values(state)] for state in states, c in 1:3]
    positions, velocities = column(first), column(last)
    zero_vectors(n) = [zeros(Float32, n) for _ in 1:rows]
    zero = zeros(Float32, rows)
    free = NamedTuple(key => zero for key in ntuple(i -> Symbol("var_", lpad(i, 2, '0')), 16))
    table = (; time = Vector{Float64}(times), t_sim = zeros(rows), sys_state = zeros(Int16, rows),
             e_mech = zeros(rows), depower = zero, steering = zero, v_app = zero,
             X = positions[:, 1], Y = positions[:, 2], Z = positions[:, 3],
             VX = velocities[:, 1], VY = velocities[:, 2], VZ = velocities[:, 3],
             # load_log needs at least one tether and one winch
             vel_kite = zero_vectors(3), l_tether = zero_vectors(1), v_reelout = zero_vectors(1),
             winch_force = zero_vectors(1), free...)
    metadata = Dict("name" => name, "solver" => solver,
                    "springs" => join(("$a $b" for (a, b) in springs), ";"),
                    "fixed" => join(findall(fixed), " "))
    mkpath(dirname(file))
    Arrow.write(file, table; compress = :lz4, colmetadata = default_colmeta(),
                metadata = merge(metadata, log_metadata()))
    return nothing
end
