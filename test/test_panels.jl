# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The forces of the panels of a wing with ContinuousAero: the tables of the coefficients, the forces of the VSM and of
# SymbolicAWEModels.jl, the derivatives, and all solvers.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using LinearAlgebra, SparseArrays
@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
@isdefined(two_plate_kite) || include(joinpath(@__DIR__, "two_plate_kite.jl"))
using ComposableAWEModels: PanelWings, SVector, SpringJacobian, SpringKernel, VortexStepMethod, panel_load, point_kernel,
                           polar_table, refresh_aero!

"""The kite after `change!`, tight at the start: at the rest length of a segment, the derivative of the force jumps."""
tight_model(change! = Returns(nothing)) = circulation_model() do set, definition, vsm_set
    change!(set, definition, vsm_set)
    foreach(segment -> segment.rest_length *= 0.999, definition.segments)
end

"""The positions in the `SysState`, multiplied by `zoom`."""
position_scaled(sam, zoom) = SysState(sam, zoom; precision = Float64).Z

"""The numbers of the struts of each panel of `wings`."""
panel_struts(wings) = [length(range) ÷ 2 for range in wings.ranges]

@testset "the tables of the coefficients" begin
    sam = circulation_model()
    (; vsm_wing, vsm_aero) = only(sam.aero)
    alphas = [-10.0; -3.3:0.0137:3.3; 0.0; 10.0]
    coefficients(panel) = [(VortexStepMethod.calculate_cl(panel, a), VortexStepMethod.calculate_cd(panel, a),
                            VortexStepMethod.calculate_cm(panel, a)) for a in alphas]
    same(table, panel) = maximum(maximum(abs, a .- b) for (a, b) in zip(table.(alphas), coefficients(panel))) < 1e-12
    @test all(panel -> same(polar_table(vsm_wing, panel, :wing), panel), vsm_aero.panels)
    # outside of a short table, the drag goes on with its slope
    panel = first(vsm_aero.panels)
    table = polar_table(vsm_wing, panel, :wing)
    @test table(10.0)[2] != table(11.0)[2] && table(10.0)[1] == table(11.0)[1]
    @test all(isnan, table(NaN))
    # a table for a part of the angles only: it ends there
    VortexStepMethod.set_polar!(panel, [0.0, 0.1, 0.3], [0.1, 0.5, 1.2], [0.01, 0.02, 0.05], [0.0, -0.1, -0.2])
    @test panel.alpha_window > 0
    table = polar_table(vsm_wing, panel, :wing)
    @test same(table, panel)
    @test table(1.0) == table(0.3)
    panel.aero_model = VortexStepMethod.INVISCID
    @test_throws "POLAR_VECTORS" polar_table(vsm_wing, panel, :main_wing)
end

@testset "after a solve, the forces are those of the VSM" begin
    # at rest: as in the original, the billowing does not follow a deformation of the wing
    sam = circulation_model((set, _, _) -> set.profile_law = 0)
    refresh_aero!(sam)
    (; vsm_solver, vsm_aero, v_ind, chord_weight) = mode = only(sam.aero)
    R, origin = run_value(sam, :wings, 1, :R_b_to_w), run_value(sam, :wings, 1, :pos_w)
    wings = point_kernel(sam).panel_wings
    wind = SVector{3}(sam.set.wind_vec)
    for (p, panel) in enumerate(vsm_aero.panels)
        corner(point) = SVector{3}(R * point)
        first_le = corner(panel.LE_point_1)
        # the VSM has the density at the origin of the wing for all panels
        inputs = [corner(panel.TE_point_1) - first_le; corner(panel.LE_point_2) - first_le;
                  corner(panel.TE_point_2) - first_le; wind + R * SVector{3}(v_ind[:, p]); R * wings.spanwise[1];
                  SVector(vsm_solver.density)]
        load = panel_load(wings.tables[p], chord_weight[p], 1.0, inputs)
        @test R' * load[1:3] ≈ vsm_solver.sol.f_body_3D[:, p] rtol = 1e-5  # the tolerance of the solve
        # the kernel has the same inputs from the points, but the density at their height
        air = [ComposableAWEModels.point_air(point_kernel(sam).point_drag, run_value(sam, :points, i, :pos_w),
                                             run_value(sam, :points, i, :vel_w), wind) for i in wings.points]
        own = ComposableAWEModels.panel_inputs(wings, 1, p, i -> SVector{3}(run_value(sam, :points, i, :pos_w)), air, R,
                                               wings.values)
        @test own[1:15] ≈ inputs[1:15] rtol = 1e-10
        @test own[16] ≈ inputs[16] rtol = 1e-3
    end
end

# from SymbolicAWEModels.jl, commit 492d79b4, with VortexStepMethod.jl 6.1.0 and the KernelBackend: the `aero_force` [N] of the
# points of the wing at the states of `move!`, with the induced velocity of the solve at the same state
const EXPECTED_FORCES = [
    [[7.78307864309321, 17.257802956773837, 35.2430653143396], [4.282968536307372, 8.801732521912685, 17.620697409295037],
     [20.302761329071153, -1.474663289728422, 98.3878345761167], [14.300987050458717, -1.8559973940129046, 56.20399714924274],
     [9.313803592725877, -24.18672886348083, 49.86923609487521], [5.521008008796542, -12.228401053868184, 24.884520236300638]],
    [[10.530562395052733, 20.974931846970122, 42.219798056905894], [5.721367917063872, 10.715130397040738, 21.218886671973625],
     [26.06797144553969, -1.4490367919680582, 110.47497767045259], [16.866547474240544, -0.6511920566688123, 60.09382026278205],
     [11.74977394645045, -24.781622156452528, 49.743258107432], [6.408745873012619, -12.358914545214938, 24.27827237522507]],
]

@testset "the forces are those of SymbolicAWEModels.jl" begin
    sam = circulation_model()
    # The original has an approximation of exp in the density of the air. Correct only this.
    approximate_exp(x) = (1 + x / 1024)^1024
    for (n, expected) in enumerate(EXPECTED_FORCES)
        move!(sam, n)
        refresh_aero!(sam)
        for (i, reference) in enumerate(expected)
            x = -(run_value(sam, :points, i, :pos_w)[3] + sam.set.height_gnd) / 8550
            @test run_value(sam, :points, i, :aero_force) ≈ reference * exp(x) / approximate_exp(x) rtol = 1e-9
        end
        @test all(iszero, run_value(sam, :points, i, :aero_force) for i in 7:length(sam.definition.points))
        # that of the wing is the sum
        R, origin = run_value(sam, :wings, 1, :R_b_to_w), run_value(sam, :wings, 1, :pos_w)
        forces = [run_value(sam, :points, i, :aero_force) for i in 1:6]
        moment = sum(cross(run_value(sam, :points, i, :pos_w) - origin, forces[i]) for i in 1:6)
        @test run_value(sam, :wings, 1, :aero_force_b) ≈ R' * sum(forces)
        @test run_value(sam, :wings, 1, :aero_moment_b) ≈ R' * moment
        @test run_value(sam, :points, 3, :aero_force_b) ≈ R' * forces[3]
    end
    # the factor for all forces, which the VSM does not have
    force = run_value(sam, :points, 1, :aero_force)
    scaled = circulation_model((_, definition, _) -> only(definition.wings).model =
        WingModel(; (name => getfield(only(definition.wings).model, name) for name in fieldnames(WingModel))...,
                  aero_scale_chord = 0.13))
    foreach(n -> (move!(scaled, n); refresh_aero!(scaled)), 1:2)
    @test run_value(scaled, :points, 1, :aero_force) ≈ 1.13 * force rtol = 1e-12
end

@testset "the SysState is that of SymbolicAWEModels.jl" begin
    sam = circulation_model()
    # from there, after two solves at the same state, as Float32: the angle of attack, the first panel and one more corner
    expected = [
        (0.5860162884006895, [[13.775135, 1.018186, 17.177195], [14.735372, 0.98486394, 16.75581],
                              [14.832616, 0.8475197, 16.941233], [13.836612, 0.81338114, 17.25487]],
         [13.739127, -1.0108805, 17.187378]),
        (0.5201888417718136, [[13.791964, 1.036372, 17.180016], [14.753558, 0.9697279, 16.750221],
                              [14.844862, 0.84017783, 16.933924], [13.850638, 0.8267615, 17.258762]],
         [13.719948, -1.0217608, 17.200382])]
    points = length(sam.definition.points)
    for (n, (aoa, corners, last_corner)) in enumerate(expected)
        move!(sam, n)
        refresh_aero!(sam)
        state = SysState(sam; precision = Float64)
        position(i) = [state.X[i], state.Y[i], state.Z[i]]
        @test length(state.X) == points + 4 * 10 + 1
        @test run_value(sam, :wings, 1, :aoa) ≈ aoa rtol = 1e-10
        @test state.AoAs == [run_value(sam, :wings, 1, :aoa)]
        for (c, corner) in enumerate(corners)
            @test position(points + c) ≈ corner rtol = 1e-6
        end
        @test position(points + 40) ≈ last_corner rtol = 1e-6
        @test position(points + 41) ≈ run_value(sam, :wings, 1, :pos_w)
        @test state.gamma_distribution == only(sam.aero).gamma
        @test [state.aero_force_x[1], state.aero_force_y[1], state.aero_force_z[1]] ≈ run_value(sam, :points, 1, :aero_force)
    end
    @test position_scaled(sam, 2.0) ≈ 2 * position_scaled(sam, 1.0)
    @test run_value(sam, :wings, 1, :station_idxs) == [1, 2, 3]
    @test [run_value(sam, :points, i, :is_wing_node) for i in 1:points] == ((1:points) .<= 6)
    # the state of a model with another number of panels
    other = circulation_model((_, _, vsm_set) -> only(vsm_set.wings).n_panels = 20)
    @test_throws "has 10 panels, but the model 20" update_sys_state!(SysState(sam), other)
end

@testset "a log of a run, without memory for each step, $solver" for solver in ("fbdf", "dnordsieckbdf_schur")
    allocated(state, sam) = @allocated update_sys_state!(state, sam)
    sam = circulation_model((set, _, _) -> set.solver = solver)
    init!(sam; prn = false)
    state = SysState(sam)
    logger = Logger(sam, 5)
    allocated(state, sam)
    for _ in 1:5
        next_step!(sam; dt = 0.05)
        @test allocated(state, sam) == 0
        @test state.gamma_distribution ≈ only(sam.aero).gamma
        log!(logger, state)
    end
    folder = mktempdir()
    save_log(logger, "panels", false; path = folder)
    states = load_log("panels"; path = folder).syslog
    @test last(states.gamma_distribution) == state.gamma_distribution
    @test last(states.X) == state.X
end

@testset "the Jacobian" begin
    fix!(names...) = (_, definition, _) -> foreach(name -> definition.points[name].fixed = true, names)
    @testset "$name" for (name, change!) in (
            "free points" => Returns(nothing),
            "a fixed leading edge point" => fix!(:le_left),
            "fixed trailing edge points" => fix!(:te_center, :te_right),
            "a fixed strut and a fixed reference point" => fix!(:le_center, :te_center, :kcu))
        sam = tight_model(change!)
        test_init!(sam)
        @test extrema(panel_struts(point_kernel(sam).panel_wings)) == (2, 3)  # some panels are on both sides of a strut
    end
    @testset "two wings with other reference points" begin
        sam = tight_model()
        integrator = init!(sam; prn = false)
        k = point_kernel(sam)
        one = k.panel_wings
        n, count, m = length(one.points), length(one.tables), length(one.shares)
        moved = [ComposableAWEModels.PanelPoint(s.strut_point + n, s.corners, s.air, s.force, s.couple) for s in one.shares]
        refs = [[[1 => -0.4, 7 => -0.6, 3 => 1.0]], [[5 => -1.0, 2 => 0.3, 8 => 0.7]]]
        two = PanelWings([one.points; one.points], [one.owners; one.owners .+ 1], [one.panels; [count+1:2count]],
                         [one.z_refs; refs[1]], [one.y_refs; refs[2]], [one.spanwise; one.spanwise], [1.0, 0.7],
                         [one.shares; moved], [one.ranges; [range .+ m for range in one.ranges]],
                         [one.offsets; 2 * one.offsets], [one.tables; one.tables], [one.values 1.5 * one.values])
        fields = [name === :panel_wings ? two : getfield(k, name) for name in fieldnames(SpringKernel)]
        kernel, half = SpringKernel(fields...), length(integrator.u) ÷ 2
        jac, p = SpringJacobian(kernel), deepcopy(integrator.p)
        values = ComposableAWEModels.parameter_values(kernel)
        p = (; tunable = [p.tunable[1:4]; values])
        u, J = integrator.u .+ 0.3 .* sin.(1:2half), copy(jac.pattern)
        # as the Jacobian of a problem, but with the parameters of the changed kernel
        nodes, _, _, _, _, panels = ComposableAWEModels.split_parameters(values, kernel)
        position, velocity = reshape(u[1:half], 3, :), reshape(u[half+1:end], 3, :)
        wind = SVector{3}(p.tunable[1:3])
        ComposableAWEModels.add_panel_derivatives!(nonzeros(J), jac, two, nodes, panels, position, velocity, wind)
        force(u) = (result = zeros(eltype(u), 3, half ÷ 3);
                    ComposableAWEModels.add_panels!(result, kernel, two, reshape(u[1:half], 3, :), reshape(u[half+1:end], 3, :),
                                                    wind, panels); vec(result))
        masses = [inv_mass for inv_mass in kernel.inv_mass for _ in 1:3]
        rows = half .+ eachindex(masses)
        @test Matrix(J)[rows, :] ≈ masses .* ForwardDiff.jacobian(force, u)[eachindex(masses), :] rtol = 1e-12
        # it needs no memory
        bytes(args...) = @allocated ComposableAWEModels.add_panel_derivatives!(args...)
        args = (nonzeros(J), jac, two, nodes, panels, position, velocity, wind)
        bytes(args...)
        @test bytes(args...) == 0
    end
end

@testset "without wind, a kite at rest has no force and finite derivatives" begin
    sam = tight_model((set, _, _) -> set.v_wind = 0.0)
    integrator = init!(sam; prn = false)
    @test iszero([run_value(sam, :points, i, :aero_force) for i in 1:6])
    J = similar(integrator.f.jac_prototype)
    integrator.f.jac(J, integrator.u, integrator.p, 0.0)
    @test all(isfinite, J.nzval)
    next_step!(sam; dt = 0.05)
    @test all(isfinite, sam.integrator.u)
end

"""Test that the kernel, the engine and the loads have the same panels, and that their forces are the same."""
function test_panels_in_run(sam)
    mode, p = only(sam.aero), sam.integrator.p
    @test ComposableAWEModels.run_parameters(sam)[6] == [mode.v_ind; mode.chord_weight']
    kernel = ComposableAWEModels.current_kernel(point_kernel(sam), p)
    u, half = sam.integrator.u, length(sam.integrator.u) ÷ 2
    accelerations = kernel(reshape(u[1:half], 3, :), reshape(u[half+1:end], 3, :), ComposableAWEModels.wind_values(p),
                           sam.set.g_earth)
    for i in 1:9
        @test accelerations[:, sam.free[i]] ≈ run_value(sam, :points, i, :force) ./ run_value(sam, :points, i, :total_mass)
    end
    # the loads are kept, and are those of a new collection of all parameters
    @test sam.loads !== nothing
    kept = run_value(sam, :wings, 1, :aero_force_b)
    sam.loads = nothing
    # not equal: the last digits can differ, depending on the processor
    @test run_value(sam, :wings, 1, :aero_force_b) ≈ kept rtol = 1e-12
    return nothing
end

@testset "a solve acts from the next step on, $solver" for solver in ("fbdf", "rodas5p_schur", "dnordsieckbdf_schur")
    sam = circulation_model((set, _, _) -> set.solver = solver)
    init!(sam; prn = false)
    mode = only(sam.aero)
    @test !iszero(mode.v_ind)
    test_panels_in_run(sam)
    # every second step
    v_ind = copy(mode.v_ind)
    next_step!(sam; dt = 0.05, vsm_interval = 2)
    @test mode.v_ind == v_ind
    next_step!(sam; dt = 0.05, vsm_interval = 2)
    @test mode.v_ind != v_ind
    test_panels_in_run(sam)
    # never
    copyto!(v_ind, mode.v_ind)
    next_step!(sam; dt = 0.05, vsm_interval = 0)
    @test mode.v_ind == v_ind
    # after an error, the last values stay
    mode.vsm_solver.max_iterations = 1
    @test_throws VortexStepMethod.SolveFailure next_step!(sam; dt = 0.05)
    @test mode.v_ind == v_ind
    @test_logs (:warn, r"main_wing.*did not converge") next_step!(sam; dt = 0.05, vsm_warn_on_fail = true)
    test_panels_in_run(sam)
    # with too little wind, without induced velocity
    next_step!(sam; dt = 0.05, vsm_min_wind = 100.0)
    @test iszero(mode.v_ind)
    test_panels_in_run(sam)
    # what a run cannot take over is an error
    sam.aero[1] = AeroNone()
    @test_throws "call init! again" next_step!(sam; dt = 0.05)
end

@testset "all solvers give the same result" begin
    results = map(("fbdf", "fbdf_schur", "rodas5p", "rodas5p_schur", "dnordsieckbdf", "dnordsieckbdf_schur")) do solver
        sam = circulation_model() do set, definition, _
            definition.winches[1].model.brake = 1.0
            set.solver, set.abs_tol, set.rel_tol = solver, 1e-7, 1e-7
        end
        init!(sam; prn = false)
        foreach(_ -> next_step!(sam; dt = 0.05), 1:10)
        [run_value(sam, :points, i, :pos_w) for i in eachindex(sam.definition.points)]
    end
    for result in results[2:end]
        @test maximum(norm, result .- results[1]) < 1e-4
    end
    set, definition, _ = two_plate_kite()
    @test norm(results[1][3] - definition.points[3].pos_ENU) > 0.1
end
nothing
