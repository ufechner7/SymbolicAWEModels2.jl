# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

"""The model of a point that starts with the velocity (1, 2, 3) m/s, without gravity, wind and drag."""
function damped_point(damping)
    set = Settings()
    set.solver, set.abs_tol, set.rel_tol, set.g_earth, set.v_wind = "FBDF", 1e-9, 1e-9, 0.0, 0.0
    definition, transforms = mktempdir() do dir
        file = joinpath(dir, "point.yaml")
        write(file, """
            points:
              headers: [name, pos_cad, type, wing_idx, transform_idx, extra_mass, body_frame_damping, world_frame_damping, area, drag_coeff]
              data:
                - [test_point, [0.0, 0.0, 100.0], DYNAMIC, nothing, nothing, 2.5, 0.0, $damping, 0.0, 0.0]
            """)
        load_authoring(file; set)
    end
    sam = SymbolicAWEModel(set, definition; transforms)
    sam.start_velocities[1] = [1, 2, 3]
    return sam
end

# without other forces, each velocity decays with the damping per unit mass [1/s] of its own axis
@testset "world_frame_damping = $damping" for (damping, rates) in
        ("[0.5, 0.0, 2.0]" => [0.5, 0.0, 2.0], "0.7" => [0.7, 0.7, 0.7])
    sam = damped_point(damping)
    @test run_value(sam, :points, :test_point, :world_frame_damping) == rates
    test_init!(sam)  # also the Jacobian
    foreach(_ -> next_step!(sam; dt = 0.1), 1:10)
    @test run_value(sam, :points, :test_point, :vel_w) ≈ [1, 2, 3] .* exp.(-rates) rtol = 1e-6
end
nothing
