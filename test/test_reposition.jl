# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# `reposition!` must turn a kite as SymbolicAWEModels.jl does, and the run must go on from there.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using LinearAlgebra, ComposableAWEModels, Test
using ComposableAWEModels: refresh_aero!

@isdefined(chained_kite) || include(joinpath(@__DIR__, "turned_kite.jl"))

const SOLVERS = [name * ending for name in ("fbdf", "rodas5p", "dnordsieckbdf") for ending in ("", "_schur")]

# from SymbolicAWEModels.jl, commit 492d79b4: position [m] and velocity [m/s] of each point after `turned_states`, by `update_vel`
const TURNED = Dict(
    false => [
     [21.222428158318, 8.259218537309, 20.733142653727, 0.053447451832, -0.019532041353, 0.36981328972],
     [21.839699587131, 8.841974176885, 21.340902349423, 0.106894903663, -0.039064082705, 0.739626579439],
     [20.729299970974, 6.677296154177, 19.712148531909, 1.056122179627, -0.152839151284, 0.348204157836],
     [21.576595634753, 7.255835069979, 19.518802259526, 1.40816290617, -0.203785535045, 0.464272210448],
     [21.000914544812, 5.804900086382, 19.067826699146, 1.760203632712, -0.254731918806, 0.58034026306],
     [21.848210208591, 6.383439002184, 18.874480426763, 2.112244359254, -0.305678302567, 0.696408315672],
     [19.835371212329, 7.194385832775, 17.859175343016, 2.464285085797, -0.356624686329, 0.812476368284],
     [20.353187724421, 6.365401809397, 17.647866212146, 2.816325812339, -0.40757107009, 0.928544420896],
     [19.848077530122, 6.736481776669, 17.320508075689, 3.168366538882, -0.458517453851, 1.044612473508],
     [10.0, 5.0, 0.0, 0.0, 0.0, 0.0],
     [18.206731275102, 6.447068147224, 14.433756729741, 3.872447991967, -0.560410221374, 1.276748578732],
     [16.565385020081, 6.15765451778, 11.547005383793, 4.224488718509, -0.611356605135, 1.392816631344],
     [14.924038765061, 5.868240888335, 8.660254037844, 4.576529445051, -0.662302988896, 1.508884683956],
     [13.282692510041, 5.57882725889, 5.773502691896, 4.928570171594, -0.713249372657, 1.624952736568],
     [11.64134625502, 5.289413629445, 2.886751345948, 5.280610898136, -0.764195756418, 1.74102078918],
    ],
    true => [
     [21.222428158318, 8.259218537309, 20.733142653727, -0.609094704256, 0.549740251278, 0.0],
     [21.839699587131, 8.841974176885, 21.340902349423, -0.842196960086, 0.796648822804, 0.0],
     [20.729299970974, 6.677296154177, 19.712148531909, -1.528135962626, -2.612505464748, 1.054059352008],
     [21.576595634753, 7.255835069979, 19.518802259526, -1.548732242287, -2.529911967705, 1.210940647992],
     [21.000914544812, 5.804900086382, 19.067826699146, -1.429289512303, -2.489892341561, 0.92971299903],
     [21.848210208591, 6.383439002184, 18.874480426763, -1.449885791964, -2.407298844518, 1.086594295013],
     [19.835371212329, 7.194385832775, 17.859175343016, -1.42484444259, -2.360069321134, 1.074673176489],
     [20.353187724421, 6.365401809397, 17.647866212146, -1.359959009981, -2.294215772256, 0.975326823511],
     [19.848077530122, 6.736481776669, 17.320508075689, -1.358440708571, -2.270382972385, 1.0],
     [10.0, 5.0, 0.0, 0.0, 0.0, 0.0],
     [18.206731275102, 6.447068147224, 14.433756729741, -1.132033923809, -1.891985810321, 0.833333333333],
     [16.565385020081, 6.15765451778, 11.547005383793, -0.905627139047, -1.513588648257, 0.666666666667],
     [14.924038765061, 5.868240888335, 8.660254037844, -0.679220354286, -1.135191486193, 0.5],
     [13.282692510041, 5.57882725889, 5.773502691896, -0.452813569524, -0.756794324128, 0.333333333333],
     [11.64134625502, 5.289413629445, 2.886751345948, -0.226406784762, -0.378397162064, 0.166666666667],
    ])

"""A run of the kite `kind` with `ContinuousAero`, after `change!(set, definition, transforms)`."""
function kite_run(kind, change! = Returns(nothing))
    set_data_path(joinpath(@__DIR__, "data", kind == "v3" ? "v3_kite" : "2plate_kite"))
    (; set, definition, transforms, vsm_set, aero) = vsm_kite_model(ComposableAWEModels, kind)
    set.solver = "dnordsieckbdf_schur"
    change!(set, definition, transforms)
    sam = SymbolicAWEModel(set, definition; transforms, vsm_set, aero)
    init!(sam; prn = false)
    return sam
end

values_of(sam, collection, quantity) =
    [run_value(sam, collection, i, quantity) for i in eachindex(getproperty(sam.definition, collection))]
turn_to!(transform, angles) = (transform.elevation, transform.azimuth, transform.heading) = angles
angles_of(sam) = [run_value(sam, :wings, 1, quantity) for quantity in (:elevation, :azimuth, :heading)]
kite_state(sam) = (values_of(sam, :points, :pos_w), values_of(sam, :points, :vel_w))

@testset "chained transforms turn as in SymbolicAWEModels.jl" begin
    for update_vel in (false, true)
        set, definition, transforms = chained_kite(ComposableAWEModels)
        sam = SymbolicAWEModel(set, definition; transforms, aero = Dict(:main_wing => AeroNone()))
        states = turned_states(ComposableAWEModels, sam; update_vel)  # before init!
        @test states ≈ stack(TURNED[update_vel]) atol = 1e-9 norm = maximum
        init!(sam; prn = false)  # it starts there
        @test stack(i -> [run_value(sam, :points, i, :pos_w); run_value(sam, :points, i, :vel_w)],
                    eachindex(definition.points)) == states
    end
end

@testset "a turn during a run: $kind" for kind in ("2plate", "v3")
    move_base!(_, definition, transforms) = begin
        only(transforms).base_pos .= [10.0, 5.0, 0.0]
        KiteGeometry.place!(definition, transforms)
    end
    sam = kite_run(kind, move_base!)
    foreach(_ -> next_step!(sam; dt = 0.05), 1:3)
    base = run_value(sam, :points, only(sam.transforms).base_point, :pos_w)
    @test base ≈ [10, 5, 0]
    lengths, tensions = values_of(sam, :tethers, :len), values_of(sam, :segments, :force)
    # does not change if all points and velocities turn together
    motion() = [dot(velocity, position - base) for velocity in values_of(sam, :points, :vel_w),
                                                  position in values_of(sam, :points, :pos_w)]
    before = motion()
    for angles in ([1.0, 0.2, 0.4], [0.6, -0.5, -0.8])
        turn_to!(only(sam.transforms), angles)
        @test reposition!(sam) === sam
        @test angles_of(sam) ≈ angles atol = 1e-8
        @test run_value(sam, :points, only(sam.transforms).base_point, :pos_w) == base
        @test motion() ≈ before rtol = 1e-9
        @test values_of(sam, :segments, :force) ≈ tensions rtol = 1e-9
        @test values_of(sam, :tethers, :len) == lengths
        # the circulation is that of the new state
        v_ind = copy(sam.aero[1].v_ind)
        refresh_aero!(sam)
        @test sam.aero[1].v_ind ≈ v_ind rtol = 1e-3
    end
    stop = sam.integrator.t + 0.05
    next_step!(sam; dt = 0.05)
    @test sam.integrator.t ≈ stop
    @test norm(angles_of(sam) - [0.6, -0.5, -0.8]) < 0.1  # it goes on from there
end

@testset "the solvers go on after a turn" begin
    ends = map(SOLVERS) do solver
        sam = kite_run("2plate", (set, _, _) -> (set.solver = solver; set.abs_tol = set.rel_tol = 1e-8))
        next_step!(sam; dt = 0.05)
        turn_to!(only(sam.transforms), [1.0, 0.2, 0.4])
        reposition!(sam)
        next_step!(sam; dt = 0.05)
        stack(values_of(sam, :points, :pos_w))
    end
    for positions in ends
        @test positions ≈ first(ends) atol = 1e-5 norm = maximum
    end
end

@testset "an error changes nothing" begin
    sam = kite_run("2plate")
    next_step!(sam; dt = 0.05)
    transform, before = only(sam.transforms), kite_state(sam)
    turn_to!(transform, [NaN, 0.0, 0.0])
    @test_throws "must be finite" reposition!(sam)
    turn_to!(transform, [1.0, 0.0, 0.0])
    transform.turn_rate = Inf
    @test_throws "must be finite" reposition!(sam; update_vel = true)
    @test kite_state(sam) == before
    # a second fixed point, which belongs to the transform
    function fix_point!(_, definition, _)
        definition.points[:steering_left].fixed = true
    end
    fixed = kite_run("2plate", fix_point!)
    before = kite_state(fixed)
    turn_to!(only(fixed.transforms), [1.0, 0.0, 0.0])
    @test_throws "it would move the fixed point steering_left" reposition!(fixed)
    @test kite_state(fixed) == before
end
nothing
