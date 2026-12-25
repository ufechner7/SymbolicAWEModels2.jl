# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The geometry of a wing with ContinuousAero: its sections must be those of SymbolicAWEModels.jl. The kite in
# test/data/2plate_kite is copied from there.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using KiteUtils, LinearAlgebra, SymbolicAWEModels2, Test
using SymbolicAWEModels2: VortexStepMethod

"""The settings, the definition, the transforms and the VSM settings of the kite with two plates, after
`change_files!(folder)` in a copy of its files."""
function two_plate_kite(change_files! = identity)
    folder = joinpath(mktempdir(), "2plate_kite")
    cp(joinpath(@__DIR__, "data", "2plate_kite"), folder)
    change_files!(folder)
    set_data_path(folder)
    set = Settings("system.yaml")
    definition, transforms = load_authoring(joinpath(folder, "particle_structural_geometry.yaml"); set)
    # not supported yet; it does not matter for the geometry
    foreach(point -> point.model.body_frame_damping = nothing, definition.points)
    vsm_set = VortexStepMethod.VSMSettings(joinpath(folder, "vsm_settings.yaml"); data_prefix = false)
    only(vsm_set.wings).spanwise_panel_distribution = VortexStepMethod.BILLOWING
    only(vsm_set.wings).billowing_percentage = 8.0
    return set, definition, transforms, vsm_set
end

const CONTINUOUS = Dict(:main_wing => ContinuousAero())

# from SymbolicAWEModels.jl, commit 492d79b4, with VortexStepMethod.jl 6.1.0
const LEFT_WEIGHT = [1.0, 0.7979184408386532, 0.5971201675930584, 0.39712016759305835, 0.19632189434746372, 0.9942403351861168,
                     0.7921587760247698, 0.5913605027791752, 0.3913605027791752, 0.1905622295335806, 0.0]
const LE = [
    -0.09805806756909267 -0.07844645405527434 -0.05883484054145591 -0.03922322702763756 -0.019611613513819126 0.0 -0.019611613513819126 -0.03922322702763756 -0.05883484054145591 -0.07844645405527434 -0.09805806756909267
    1.0 0.8 0.6 0.4 0.2 0.0 -0.2 -0.4 -0.6 -0.8 -1.0
    2.059219418950934 2.157277486520026 2.2553355540891182 2.3533936216582103 2.4514516892273024 2.5495097567963945 2.4514516892273024 2.3533936216582103 2.2553355540891182 2.157277486520026 2.059219418950934
]
const TE = [
    0.9413574486632842 0.942007512464094 0.9419958134838637 0.9616074269976823 1.0008423530055492 1.0394155162323764 1.0008423530055492 0.9616074269976825 0.941995813483864 0.942007512464094 0.9413574486632842
    1.0 0.854837484340545 0.6874167672393495 0.48741676723934957 0.2548374843405449 0.0 -0.25483748434054476 -0.4874167672393494 -0.6874167672393494 -0.8548374843405449 -1.0
    2.1572774865200244 2.3709748251232288 2.5394065148870766 2.6374645824561687 2.665149027830505 2.6475678243654848 2.665149027830505 2.6374645824561687 2.5394065148870766 2.3709748251232288 2.1572774865200244
]
const LE_OFFSET = [
    0.0 -0.00020411366889247495 -0.00028239080074757283 -0.0002823908007476353 -0.00036066793260272276 0.0005647816014950842 0.0007688952703874471 0.0008471724022425381 0.0008471724022425797 0.0009254495340976637 0.0
    0.0 0.002081559161346891 0.0028798324069415626 0.0028798324069416736 0.0036781056525362343 0.005759664813883236 0.007841223975230183 0.008639497220824799 0.008639497220824799 0.00943777046641936 0.0
    0.0 -0.0010205683444621805 -0.0014119540037378364 -0.0014119540037378364 -0.0018033396630130483 0.002823908007475673 0.0038444763519374092 0.004235862011213065 0.004235862011213065 0.004627247670488721 0.0
]
const TE_OFFSET = [
    0.0 -0.019165663381901066 -0.038867253007804914 -0.0388672530078048 -0.019322217645611373 0.0005647816014950902 -0.018192654442621192 -0.03773768980481429 -0.03773768980481451 -0.018036100178910885 0.0
    0.0 0.05691904350189181 0.09029659964629111 0.09029659964629122 0.05851558999308115 0.005759664813883236 -0.04699626036531457 -0.07877727001852458 -0.07877727001852464 -0.04539971387412545 0.0
    0.0 0.11461870268965013 0.1846009392251302 0.1846009392251302 0.11383593137109882 0.0028239080074752287 0.11948374738605017 0.1902487552400811 0.1902487552400811 0.12026651870460103 0.0
]
const AERO_CENTER = [
    0.16925510905685948 0.18402944673342309 0.20117862972178321 0.22322729147739503 0.24766818258799242 0.24766818258799242 0.22322729147739506 0.20117862972178327 0.18402944673342309 0.16925510905685948
    0.9065579914403903 0.717657627395106 0.5218541918098374 0.3179164769145192 0.1069397761216681 -0.10693977612166813 -0.31791647691451913 -0.5218541918098374 -0.7176576273951059 -0.9065579914403903
    2.14742009277277 2.268602398550307 2.3753823280731536 2.4645916222701674 2.5394226166981504 2.5394226166981504 2.4645916222701674 2.3753823280731536 2.268602398550307 2.14742009277277
]

"""Test that the wing has the sections of SymbolicAWEModels.jl."""
function test_sections(mode)
    sections = mode.vsm_wing.refined_sections
    @test mode.wing_segments == [(1, 2), (3, 4), (5, 6)]
    @test mode.section_left_strut == [1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2]
    @test mode.section_left_weight ≈ LEFT_WEIGHT rtol = 0 atol = 1e-12
    for (values, expected) in (stack(section -> section.LE_point, sections) => LE,
                               stack(section -> section.TE_point, sections) => TE,
                               mode.section_le_offset => LE_OFFSET, mode.section_te_offset => TE_OFFSET,
                               stack(panel -> panel.aero_center, mode.vsm_aero.panels) => AERO_CENTER)
        @test size(values) == size(expected)
        @test maximum(abs, values - expected) < 1e-12
    end
    return nothing
end

@testset "the sections are those of SymbolicAWEModels.jl" begin
    set, definition, transforms, vsm_set = two_plate_kite()
    @test length(definition.canopy_faces) == 2
    sam = SymbolicAWEModel(set, definition; transforms, vsm_set, aero = CONTINUOUS)
    mode = only(sam.aero)
    @test mode isa ContinuousAero
    test_sections(mode)
    @test mode.vsm_solver.density == 1.225
    @test mode.aero_scale_chord == 0
    # each run has its own wing, and the settings are not changed
    other = SymbolicAWEModel(set, definition; transforms, vsm_set, aero = CONTINUOUS)
    @test only(other.aero).vsm_wing !== mode.vsm_wing
    @test isempty(only(vsm_set.wings).geometry_file)
end

@testset "fewer aerodynamic sections than stations" begin
    # without the section in the middle
    set, definition, transforms, vsm_set = two_plate_kite() do folder
        file = joinpath(folder, "aero_geometry.yaml")
        lines = readlines(file)
        kept = filter(line -> !occursin("0.0, 2.5, 0.5", line), lines)
        @test length(kept) == length(lines) - 1
        write(file, join(kept, "\n"))
    end
    @test_throws "use_prior_polar" SymbolicAWEModel(set, definition; vsm_set, aero = CONTINUOUS)
    only(vsm_set.wings).use_prior_polar = true
    test_sections(only(SymbolicAWEModel(set, definition; transforms, vsm_set, aero = CONTINUOUS).aero))
end

@testset "the settings of the project file, and the aero_mode of the row" begin
    set, definition, transforms, _ = two_plate_kite() do folder
        file = joinpath(folder, "vsm_settings.yaml")
        write(file, replace(read(file, String), "spanwise_panel_distribution: SPLIT_PROVIDED" =>
                            "spanwise_panel_distribution: BILLOWING\n      billowing_percentage: 8.0"))
        file = joinpath(folder, "particle_structural_geometry.yaml")
        write(file, replace(read(file, String), "dynamics_type: PARTICLE_DYNAMICS" =>
                            "dynamics_type: PARTICLE_DYNAMICS\n      aero_mode: continuous_aero\n      aero_scale_chord: 0.13"))
    end
    mode = only(SymbolicAWEModel(set, definition; transforms).aero)
    test_sections(mode)
    @test mode.aero_scale_chord == 0.13
    # a model that is only read has no engine
    mode = only(SymbolicAWEModel(nothing, definition).aero)
    @test mode isa ContinuousAero && mode.engine === nothing
    @test_throws "only in a SymbolicAWEModel with settings" mode.vsm_wing
end

@testset "what is not supported is an error" begin
    set, definition, _, vsm_set = two_plate_kite()
    solver_option!(option) = v -> setproperty!(v.solver_settings, option, true)
    settings_cases = [
        "BILLOWING" => v -> (only(v.wings).spanwise_panel_distribution = VortexStepMethod.SPLIT_PROVIDED),
        "must have one wing" => v -> push!(v.wings, deepcopy(only(v.wings))),
        "flow_curvature" => solver_option!(:flow_curvature),
        "correct_aoa" => solver_option!(:correct_aoa),
        "is_with_viscous_drag_correction" => solver_option!(:is_with_viscous_drag_correction),
        "is_with_attached_trailed_force" => solver_option!(:is_with_attached_trailed_force),
    ]
    for (message, change!) in settings_cases
        changed = deepcopy(vsm_set)
        change!(changed)
        @test_throws message SymbolicAWEModel(set, definition; vsm_set = changed, aero = CONTINUOUS)
    end
    stations(definition) = definition.spanwise_stations
    cases = [
        "it needs two points" => d -> (stations(d)[1].points = [1, 2, 7]),
        "at least two stations" => d -> deleteat!(stations(d), 2:3),
        "from -y to +y" => d -> ((stations(d)[1].points, stations(d)[3].points) = (stations(d)[3].points, stations(d)[1].points)),
    ]
    for (message, change!) in cases
        changed = copy(definition)
        change!(changed)
        @test_throws message SymbolicAWEModel(set, changed; vsm_set, aero = CONTINUOUS)
    end
    # the forces are missing: this must not run without them
    sam = SymbolicAWEModel(set, definition; vsm_set, aero = CONTINUOUS)
    @test_throws "forces are not supported yet" init!(sam; prn = false)
    @test_throws "forces are not supported yet" run_value(sam, :wings, 1, :aero_force_b)
end
nothing
