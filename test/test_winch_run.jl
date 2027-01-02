# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
using LinearAlgebra: norm

"""A weight on three tethers from the ground, of three, two and one segments. The drums are the lists of the `winches`.
With a `pulley`, two more weights hang on a rope over a pulley at the weight."""
function winch_model(; winches = [[:long]], pulley = false, solver = "FBDF", tol = 1e-8, law = 0, first_end = true,
                     winch = (;), v_wind = 5.0)
    set = Settings()
    set.solver, set.abs_tol, set.rel_tol, set.g_earth = solver, tol, tol, 9.81
    set.v_wind, set.upwind_dir, set.profile_law, set.cd_tether = v_wind, -90.0, law, 0.958
    set.rho_0, set.temp_ref, set.height_gnd, set.rho_tether = 1.225, 15.0, 0.0, 724.0
    set.h_ref, set.alpha, set.z0 = 6.0, 0.08163, 0.0002
    set.drum_radius, set.gear_ratio, set.inertia_total, set.f_coulomb, set.c_vf = 0.1, 2.0, 0.05, 20.0, 3.0
    free(name, pos_ENU, extra_mass = 0.0) = Point(; name, pos_ENU, extra_mass,
        model = PointModel(; world_frame_damping = 0.2, area = 0.01, drag_coeff = 1.0))
    points = [Point(; name = :drum, pos_ENU = [0.0, 0, 100], fixed = true),
              Point(; name = :side, pos_ENU = [30.0, 0, 90], fixed = true),
              free(:p1, [0.0, 0, 90]), free(:p2, [0.0, 0.5, 80]), free(:weight, [0.0, 0, 70], 5.0),
              free(:q1, [15.0, 0, 80])]
    line(name, a, b) = KiteGeometry.line_segment(name, first_end ? (a, b) : (b, a), set; diameter = 0.006,
        unit_stiffness = 20000.0, density = 724.0, model = SegmentSpring(; unit_damping = 400.0))
    segments = [line(:s1, :drum, :p1), line(:s2, :p1, :p2), line(:s3, :p2, :weight), line(:t1, :side, :q1),
                line(:t2, :q1, :weight), line(:u1, :drum, :weight)]
    pulleys = Pulley[]
    if pulley
        append!(points, [free(:left, [-0.5, 0, 68], 1.0), free(:right, [0.5, 0, 68], 1.2)])
        append!(segments, [line(:left_rope, :weight, :left), line(:right_rope, :weight, :right)])
        push!(pulleys, Pulley(; name = :pulley, segments = (:left_rope, :right_rope),
                              model = PulleyModel(; type = "DYNAMIC")))
    end
    tethers = [Tether(; name = :long, segments = [:s1, :s2, :s3]), Tether(; name = :aside, segments = [:t1, :t2]),
               Tether(; name = :short, segments = [:u1])]
    winches = [Winch(; name = Symbol(:winch, w), tethers = names, winch_point = :aside in names ? :side : :drum,
                     model = WinchModel(; winch...)) for (w, names) in enumerate(winches)]
    return SymbolicAWEModel(set, system_definition("winch", set; points, segments, pulleys, tethers, winches))
end

normalized(v) = v / norm(v)
steps!(sam, n; dt = 0.02) = foreach(_ -> next_step!(sam; dt), 1:n)
winch(sam, quantity, id = :winch1) = run_value(sam, :winches, id, quantity)
set_winch!(sam, quantity, value, id = :winch1) = set_run_value!(sam, :winches, id, quantity, value)
len(sam, id = :long) = run_value(sam, :tethers, id, :len)

const SYSTEMS = (one = (; winches = [[:long]]), two_tethers = (; winches = [[:long, :short]]),
                 two_winches = (; winches = [[:short], [:aside]], first_end = false),
                 pulley = (; winches = [[:long], [:aside]], pulley = true))

@testset "the Jacobian with winches: $name, profile law $law" for (name, system) in pairs(SYSTEMS), law in (0, 3)
    sam = winch_model(; system..., law)
    test_init!(sam)
    init!(sam; prn = false)
    test_derivatives(sam)
    changes = ((:winches, 1, :set_value, 2.0), (:winches, 1, :gear_ratio, 3.0), (:winches, 1, :drum_radius, 0.2),
               (:winches, 1, :coulomb_friction, 50.0), (:winches, 1, :viscous_coefficient, 10.0),
               (:winches, 1, :inertia_total, 0.1), (:winches, 1, :friction_epsilon, 2.0),
               (:segments, :s1, :density, 2000.0), (:segments, :u1, :diameter, 0.01), (:tethers, :long, :len, 29.0),
               (:winches, 1, :speed_controlled, true), (:winches, 1, :speed_controlled, false), (:winches, 1, :brake, true))
    for change in changes
        before = copy(sam.integrator.p.tunable)
        set_run_value!(sam, change...)
        @test sam.integrator.p.tunable != before
        # the parameters are those of a new kernel
        kernel = ComposableAWEModels.point_kernel(sam)
        @test sam.integrator.p.tunable[5:end] ≈ ComposableAWEModels.parameter_values(kernel)
        test_derivatives(sam)
    end
end

@testset "all solvers agree" begin
    results = map(("fbdf", "rodas5p", "dnordsieckbdf", "fbdf_schur", "rodas5p_schur", "dnordsieckbdf_schur")) do solver
        sam = winch_model(; SYSTEMS.pulley..., solver)
        init!(sam; prn = false)
        set_winch!(sam, :set_value, -1.0)
        steps!(sam, 25)
        set_winch!(sam, :brake, true)
        steps!(sam, 10)
        set_winch!(sam, :brake, false)
        steps!(sam, 15)
        sam.integrator.u
    end
    @test abs(results[1][end-2]) > 0.1  # the second winch moves
    for result in results[2:end]
        @test result ≈ results[1] rtol = 1e-6
    end
end

@testset "the rates of the right-hand side are those of the forces" begin
    sam = winch_model(; SYSTEMS.two_tethers...)
    init!(sam; prn = false)
    set_winch!(sam, :set_value, 1.0)
    steps!(sam, 20)
    integrator = sam.integrator
    rates = similar(integrator.u)
    integrator.f(rates, integrator.u, integrator.p, integrator.t)
    half = length(rates) ÷ 2
    @test rates[end-2] ≈ winch(sam, :acc)
    @test rates[half-2] == winch(sam, :vel)
    # by hand: the first segments of both tethers pull at the drum
    pull = -sum(run_value(sam, :segments, s, :force) * normalized(run_value(sam, :points, p, :pos_w) - [0, 0, 100])
                for (s, p) in ((:s1, :p1), (:u1, :weight)))
    @test winch(sam, :force) ≈ pull
    ratio = 0.1 / 2.0
    speed = winch(sam, :vel) / ratio
    friction = speed / hypot(speed, 6.0) * 20.0 * ratio + 3.0 * speed * ratio^2
    @test winch(sam, :friction) ≈ friction
    @test winch(sam, :acc) ≈ ratio * (1.0 + ratio * norm(pull) - friction) / 0.05
    # the force on the weight, with its present mass
    weight = sam.free[5]
    mass, vel = run_value(sam, :points, :weight, :total_mass), run_value(sam, :points, :weight, :vel_w)
    @test rates[half .+ (3weight-2:3weight)] ≈ run_value(sam, :points, :weight, :force) / mass - 0.2 * vel
    # the length of both tethers grows by the same, and with it the mass
    reeled = integrator.u[half-2]
    @test len(sam) ≈ 10.0 + norm([0, 0.5, 10]) * 2 + reeled
    @test len(sam, :short) ≈ 30.0 + reeled
    @test run_value(sam, :segments, :u1, :rest_length) ≈ 30.0 + reeled
    rope = 724.0 * π * 0.003^2 / 2
    aside = run_value(sam, :segments, :t2, :rest_length)
    @test mass ≈ 5.0 + rope * (len(sam) / 3 + len(sam, :short) + aside)
end

@testset "a speed-controlled winch is a tether whose length is set" begin
    sam = winch_model(; winch = (; speed_controlled = true, init_vel = 0.5))
    @test winch(sam, :vel) == 0.5
    init!(sam; prn = false)
    start = len(sam)
    steps!(sam, 50)
    @test winch(sam, :vel) ≈ 0.5
    @test len(sam) ≈ start + 0.5
    set_winch!(sam, :vel, -1.0)
    steps!(sam, 50)
    @test len(sam) ≈ start - 0.5
end

@testset "a brake stops the tether, and keeps the speed" begin
    sam, free_winch = winch_model(), winch_model()
    foreach(s -> init!(s; prn = false), (sam, free_winch))
    foreach(s -> steps!(s, 20), (sam, free_winch))
    speed, start = winch(sam, :vel), len(sam)
    @test speed > 0.01
    set_winch!(sam, :brake, true)
    @test winch(sam, :brake) === true
    steps!(sam, 20)
    @test len(sam) ≈ start atol = 1e-8
    @test winch(sam, :vel) == speed
    @test winch(sam, :acc) == 0
    set_winch!(sam, :brake, false)
    @test winch(sam, :vel) == speed
    steps!(sam, 5)
    @test len(sam) > start
    # braked from the start
    braked = winch_model(; winch = (; brake = true, init_vel = 0.3))
    init!(braked; prn = false)
    steps!(braked, 5)
    @test len(braked) ≈ 10.0 + 2norm([0, 0.5, 10])
    @test winch(braked, :vel) == 0.3
    set_winch!(braked, :vel, 0.4)
    set_winch!(braked, :brake, false)
    @test braked.integrator.u[end-2] == 0.4
end

@testset "a change of a segment on a winch keeps the loads" begin
    sam = winch_model()
    init!(sam; prn = false)
    steps!(sam, 20)
    foreach(k -> test_kept_loads(sam, k, :unit_stiffness, 1.1), sam.definition.tethers[1].segments)
end

@testset "the reeled-out tether keeps its mass after a change of a segment" begin
    sam = winch_model()
    init!(sam; prn = false)
    start = len(sam)
    foreach(_ -> next_step!(sam; dt = 0.02, set_values = [10.0]), 1:20)
    reeled = len(sam) - start
    @test reeled > 0.1
    # the mass of half a segment, for the density of the first segment and for that of the others
    half(density) = density * π * 0.003^2 * len(sam) / 3 / 2
    masses() = [run_value(sam, :points, id, :total_mass) for id in (:p1, :p2)]
    integrator, places = sam.integrator, sam.free[[3, 4]]
    # the acceleration that the solver uses is the force divided by the present mass
    function test_accelerations()
        rates = similar(integrator.u)
        integrator.f(rates, integrator.u, integrator.p, integrator.t)
        for (id, place) in zip((:p1, :p2), places)
            force, vel = run_value(sam, :points, id, :force), run_value(sam, :points, id, :vel_w)
            @test rates[length(rates) ÷ 2 .+ (3place-2:3place)] ≈
                  force / run_value(sam, :points, id, :total_mass) - 0.2 * vel
        end
    end
    @test masses() ≈ [2half(724.0), 2half(724.0)]
    for (quantity, value) in (:unit_stiffness => 21000.0, :unit_damping => 410.0)
        set_run_value!(sam, :segments, :s1, quantity, value)
        @test masses() ≈ [2half(724.0), 2half(724.0)]
        test_accelerations()
    end
    # the density also counts for what the winch has reeled out
    set_run_value!(sam, :segments, :s1, :density, 1448.0)
    @test masses() ≈ [half(1448.0) + half(724.0), 2half(724.0)]
    test_accelerations()
end

@testset "the length of a tether on a winch can be set" begin
    sam = winch_model(; SYSTEMS.two_tethers...)
    init!(sam; prn = false)
    steps!(sam, 20)
    speed, short = winch(sam, :vel), len(sam, :short)
    @test short > 30.001
    position = run_value(sam, :points, :weight, :pos_w)
    set_unstretched_length!(sam, :long, 29.0)
    @test len(sam) == 29.0
    @test len(sam, :short) == short
    @test winch(sam, :vel) == speed
    @test run_value(sam, :points, :weight, :pos_w) == position
    @test ComposableAWEModels.run_parameters(sam)[2][3, 1] ≈ 29.0 / 3
    test_derivatives(sam)
    steps!(sam, 5)
    @test len(sam) - 29.0 ≈ len(sam, :short) - short
    init!(sam; prn = false)  # keeps only the length that was set
    @test len(sam) == 29.0
    @test len(sam, :short) ≈ 30.0
    @test winch(sam, :vel) == 0
end

@testset "set_values are the torques of the winches, $solver" for solver in ("FBDF", "Rodas5P", "DNordsieckBDF")
    model() = (sam = winch_model(; SYSTEMS.two_winches..., solver); init!(sam; prn = false); sam)
    sam, separate = model(), model()
    for torques in ([-1.0, 0.5], nothing, [-1.0, 0.5], [0.5, 0.0])
        next_step!(sam; set_values = torques, dt = 0.05)
        torques === nothing || foreach((w, torque) -> set_winch!(separate, :set_value, torque, w), 1:2, torques)
        next_step!(separate; dt = 0.05)
        @test sam.integrator.p.tunable == separate.integrator.p.tunable
        @test sam.integrator.u ≈ separate.integrator.u rtol = 1e-6
    end
    @test winch(sam, :set_value) == 0.5
    # the steady torque is that without acceleration
    @test winch_force(sam) == [norm(winch(sam, :force, w)) for w in 1:2]
    foreach(w -> set_winch!(sam, :set_value, calc_steady_torque(sam)[w], w), 1:2)
    @test [winch(sam, :acc, w) for w in 1:2] ≈ [0, 0] atol = 1e-12
    before = copy(sam.integrator.p.tunable)
    for wrong in ([1.0], [1.0, 2.0, 3.0], [1.0, NaN], [1.0, 2.0 + 1.0im], [1.0, big"1e400"], Any[1.0, "2"])
        @test_throws "set_values" next_step!(sam; set_values = wrong)
        @test sam.integrator.p.tunable == before
    end
    init!(sam; prn = false)
    @test winch(sam, :set_value) == 0
end

@testset "set_values do not restart a multistep method" begin
    steps = map((1, 0)) do change
        sam = winch_model(; tol = 1e-6)
        init!(sam; prn = false)
        foreach(i -> next_step!(sam; set_values = [0.001 * change * i], dt = 0.02), 1:100)
        sam.integrator.stats.naccept
    end
    @test steps[1] < 1.5 * steps[2]
end

@testset "SysState has the present length and tensions" begin
    allocated(state, sam) = @allocated update_sys_state!(state, sam)
    sam = winch_model(; SYSTEMS.pulley...)
    state = SysState(sam; precision = Float64)
    init!(sam; prn = false)
    steps!(sam, 10)
    update_sys_state!(state, sam)
    @test state.l_tether ≈ unstretched_length(sam)
    @test state.pulley_len == [run_value(sam, :pulleys, :pulley, :len)]
    @test state.spring_force[1] == run_value(sam, :segments, :s1, :force)
    allocated(state, sam)  # can compile
    @test allocated(state, sam) == 0
    logger = Logger(sam, 3; precision = Float64)
    for i in 1:3
        i == 3 && set_winch!(sam, :brake, true, :winch2)
        next_step!(sam; set_values = [0.1i, -0.2i], dt = 0.02)
        @test allocated(state, sam) == 0 || i == 3  # a change of the brake collects the parameters again
        for (field, quantity) in ((:v_reelout, :vel), (:set_torque, :set_value), (:winch_acc, :acc),
                                  (:winch_friction, :friction))
            @test getproperty(state, field) ≈ [winch(sam, quantity, w) for w in 1:2]
        end
        @test state.winch_force ≈ winch_force(sam)
        log!(logger, state)
    end
    @test state.v_reelout[2] != 0  # braked, but it keeps its speed
    path = mktempdir()
    save_log(logger, "winch"; path)
    @test load_log("winch"; path).syslog.set_torque ≈ [[0.1, -0.2], [0.2, -0.4], [0.3, -0.6]]
    @test_throws "winches" update_sys_state!(SysState(winch_model(; pulley = true)), sam)
end

@testset "a winch from YAML" begin
    yaml(columns, values) = """
        points:
          headers: [name, pos_cad, type, extra_mass]
          data:
            - [ground, [0.0, 0.0, 0.0], STATIC, 0.0]
            - [kite, [0.0, 0.0, 60.0], DYNAMIC, 1.0]
        tethers:
          headers: [name, start_point, end_point, n_segments, diameter_mm, density]
          data:
            - [main, ground, kite, 3, 4.0, 724.0]
        winches:
          headers: [name, tether_idxs, winch_point, $columns]
          data:
            - [drum, [main], ground, $values]
        """
    set = Settings()
    function load(columns, values)
        file = joinpath(mktempdir(), "winch.yaml")
        write(file, yaml(columns, values))
        definition, transforms = load_authoring(file; set)
        return SymbolicAWEModel(set, definition; transforms)
    end
    sam = load("gear_ratio, inertia_total, brake, friction_epsilon", "4.0, 0.3, 1.0, 5.0")
    @test winch(sam, :gear_ratio, :drum) == 4.0
    @test winch(sam, :inertia_total, :drum) == 0.3
    @test winch(sam, :brake, :drum) === true
    @test winch(sam, :friction_epsilon, :drum) == 5.0
    @test winch(sam, :drum_radius, :drum) == set.drum_radius
    @test winch(sam, :coulomb_friction, :drum) == set.f_coulomb
    sam = load("dynamics", "{model: TorqueWinch, friction_epsilon: 3.0}")
    @test winch(sam, :friction_epsilon, :drum) == 3.0
    @test_throws "only the dynamics TorqueWinch" load("dynamics", "{model: CascadedLengthWinch}")
    @test_throws "no field friction_epslion" load("dynamics", "{model: TorqueWinch, friction_epslion: 3.0}")
    @test_throws "friction_epsilon must be a number" load("dynamics", "{model: TorqueWinch, friction_epsilon: small}")
end

@testset "the dynamics can be a TorqueWinch, as in SymbolicAWEModels.jl" begin
    dynamics = TorqueWinch(; friction_epsilon = 3)
    sam = winch_model(; winch = (; dynamics))
    @test winch(sam, :friction_epsilon) === 3.0
    dynamics.friction_epsilon = 4.0  # the model has its own copy
    init!(sam; prn = false)
    @test winch(sam, :friction_epsilon) === 3.0
    @test winch(winch_model(; winch = (; dynamics = TorqueWinch())), :friction_epsilon) === 6.0
    @test KiteGeometry.document_cell(dynamics) == Dict("model" => "TorqueWinch", "friction_epsilon" => 4.0)
end

@testset "a tether is reeled in up to a minimum length" begin
    shortest = ComposableAWEModels.MIN_TETHER_LENGTH
    for solver in ("FBDF", "Rodas5P_schur", "DNordsieckBDF_schur"), dt in (0.02, 5.0)
        sam = winch_model(; solver, tol = 1e-6, winch = (; speed_controlled = true, init_vel = -40.0))
        init!(sam; prn = false)
        @test_throws "reeled in the whole tether long" steps!(sam, ceil(Int, 2 / dt); dt)
        @test 0.7 < sam.integrator.t < 0.8  # 30 m with 40 m/s
        # it can be let out again
        set_unstretched_length!(sam, :long, 30.0)
        set_winch!(sam, :vel, 0.0)
        steps!(sam, 2; dt = 0.02)
        @test len(sam) ≈ 30.0
    end
    # the solver can try lengths below the minimum: the rates must be finite, with the right derivatives of the forces
    sam = winch_model()
    init!(sam; prn = false)
    integrator = sam.integrator
    half = length(integrator.u) ÷ 2
    for reeled in (-29.999, -len(sam), -40.0)
        integrator.u[half-2] = reeled
        rates = similar(integrator.u)
        integrator.f(rates, integrator.u, integrator.p, integrator.t)
        @test all(isfinite, rates)
        test_derivatives(sam)
    end
    # the same minimum for all ways to set a length
    sam = winch_model()
    @test_throws "at least $shortest m" set_unstretched_length!(sam, :long, shortest / 2)
    set_unstretched_length!(sam, :long, shortest)
    init!(sam; prn = false)
    @test len(sam) == shortest
    @test_throws "at least $shortest m" set_unstretched_length!(sam, :long, shortest / 2)
    @test len(sam) == shortest
    sam = winch_model()
    foreach(s -> (sam.definition.segments[s].rest_length = shortest / 6), (:s1, :s2, :s3))
    @test_throws "at least $shortest m" init!(sam; prn = false)
end

@testset "what is not possible with a winch is an error" begin
    @test_throws "tether long: it can only be once" winch_model(; winches = [[:long], [:long]])
    @test_throws "at least one tether" winch_model(; winches = [Symbol[]])
    @test_throws "does not start or end" winch_model(; winches = [[:long, :aside]])
    for brake in (NaN, Inf, -Inf)
        @test_throws "brake must be a finite number" init!(winch_model(; winch = (; brake)); prn = false)
    end
    # a fixed point in the middle of a tether: the forces of both sides would cancel
    definition = copy(winch_model().definition)
    definition.points[:p1].fixed = true
    definition.winches[1].winch_point = 3
    @test_throws "does not start or end" SymbolicAWEModel(Settings(), definition)
    for quantity in (:inertia_total, :gear_ratio, :drum_radius)
        sam = winch_model()
        setproperty!(sam.definition.winches[1], quantity, 0.0)
        @test_throws "$quantity must be positive" init!(sam; prn = false)
    end
    sam = winch_model()
    sam.definition.winches[1].winch_point = 5
    @test_throws "must be fixed" init!(sam; prn = false)
    sam = winch_model()
    @test_throws "only after init!" set_winch!(sam, :vel, 1.0)
    @test_throws "before init!" set_winch!(sam, :set_value, 1.0)
    init!(sam; prn = false)
    before = copy(sam.integrator.p.tunable)
    @test_throws "positive" set_winch!(sam, :inertia_total, 0.0)
    @test_throws "true or false" set_winch!(sam, :brake, 0.5)
    @test_throws "zero or positive" set_winch!(sam, :coulomb_friction, -1.0)
    @test_throws "finite" set_winch!(sam, :set_value, NaN)
    @test_throws "finite" set_winch!(sam, :vel, Inf)
    @test_throws "follows from the rest" set_winch!(sam, :acc, 1.0)
    @test sam.integrator.p.tunable == before
    # reeled in completely
    sam = winch_model(; winch = (; speed_controlled = true, init_vel = -40.0))
    init!(sam; prn = false)
    @test_throws "reeled in the whole tether long" steps!(sam, 100)
end
nothing
