# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The circulation of a wing with ContinuousAero must be that of SymbolicAWEModels.jl at the same state. Without `init!`,
# `refresh_aero!` uses the state in which a run would start.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using LinearAlgebra, ComposableAWEModels, Test
using ComposableAWEModels: VortexStepMethod, refresh_aero!

@isdefined(two_plate_kite) || include(joinpath(@__DIR__, "two_plate_kite.jl"))

# after the first and the second solve, from SymbolicAWEModels.jl, commit 492d79b4, with VortexStepMethod.jl 6.1.0 and the
# KernelBackend, at the states of `move!`
const EXPECTED = [
    (gamma = [4.680559773745306, 6.142343577426549, 7.105135182854362, 7.9164220741396445, 7.794711189775545,
              8.029821365651467, 7.934966769832456, 8.223613604571991, 7.626392547180837, 6.046799524105811],
     v_ind = [
        -0.19073657761203805 0.09860610082889015 0.35943428029462227 0.7208604365741368 0.512419814359298 0.5715326366603128 0.3607521152052575 0.7300771680535085 0.4912902439706861 -0.004967219335932249
        -2.9712167553934252 -1.6642142661364268 -1.014630307505328 -0.5289603329122773 0.3026869012551303 -0.3946737203361985 0.25624231162178557 1.4569348210499313 2.4983064890833906 4.269673847165373
        -2.742505387074579 -1.9569767340769737 -1.88704638055881 -2.723449786409115 -1.1604440112140857 -1.6626261328068161 -1.2220268401015988 -2.7498776968820406 -2.7950542965455645 -3.5789701540984
     ],
     chord_weight = [0.498498863756085, 0.4993843397494383, 0.49997745410804706, 0.5005751126162525, 0.5009995641242819,
              0.5002375660257479, 0.49932476227708633, 0.4999683613248618, 0.5006487285911411, 0.5016393812931081]),
    (gamma = [5.4385940849535865, 7.021992075747197, 7.921528996694886, 8.61818809108123, 8.412517411708052,
              8.399529949606011, 8.627539871208214, 7.8322551236466, 6.8820984855006015, 5.335069487022311],
     v_ind = [
        -0.2174691374479649 0.18343784874752567 0.41096564379153355 0.6855466239860842 0.4732581093259268 0.5192192285752759 0.6395689922353445 0.3111184500593043 0.06696391642850463 -0.28913347480899176
        -3.648071213093227 -2.031541753114638 -1.1347758890961444 -0.542129521996148 0.31304998913947174 -0.44467089124231196 0.4707358413757674 1.0104127929536353 1.792649955088717 3.3347475645676194
        -3.3357232783594877 -2.397905206219496 -2.1859889458294393 -2.93116857717217 -1.4716484424550755 -1.3983820837106975 -2.8747793864139295 -1.996323025887503 -2.1200937485103952 -2.9689798568475307
     ],
     chord_weight = [0.4985893367517267, 0.49941673180214896, 0.49995990323035067, 0.500509114722241, 0.5015794289454888,
              0.5008475354580885, 0.4992921048517531, 0.4999325772245128, 0.500648378783588, 0.5016847631684842]),
]

frozen(mode) = copy(mode.gamma), copy(mode.v_ind), copy(mode.chord_weight)

@testset "the circulation is that of SymbolicAWEModels.jl" begin
    sam = circulation_model()
    mode = only(sam.aero)
    # the second solve starts from the result of the first one
    for (n, expected) in enumerate(EXPECTED)
        move!(sam, n)
        refresh_aero!(sam)
        for name in keys(expected)
            values = getproperty(mode, name)
            @test size(values) == size(expected[name])
            @test values ≈ expected[name] rtol = 1e-8
        end
    end
    # the original approximates the exponential function
    @test mode.vsm_solver.density ≈ 1.2899513885417826 rtol = 1e-7
    # the VSM has the present struts, in the frame of the wing
    R, origin = run_value(sam, :wings, 1, :R_b_to_w), run_value(sam, :wings, 1, :pos_w)
    for (section, (le, te)) in zip(mode.vsm_wing.unrefined_sections, mode.wing_segments)
        @test section.LE_point ≈ R' * (run_value(sam, :points, le, :pos_w) - origin)
        @test section.TE_point ≈ R' * (run_value(sam, :points, te, :pos_w) - origin)
    end
end

@testset "too little wind" begin
    sam = circulation_model()
    mode = only(sam.aero)
    move!(sam, 1)
    refresh_aero!(sam)
    gamma, v_ind, chord_weight = frozen(mode)
    refresh_aero!(sam; vsm_min_wind = 100.0)
    @test iszero(mode.v_ind)
    @test mode.gamma == gamma && mode.chord_weight == chord_weight  # for the next solve
    refresh_aero!(sam)
    @test mode.v_ind ≈ v_ind rtol = 1e-3
end

@testset "a solve that fails" begin
    sam = circulation_model()
    mode = only(sam.aero)
    move!(sam, 1)
    refresh_aero!(sam)
    before = frozen(mode)
    move!(sam, 2)
    mode.vsm_solver.max_iterations = 1
    @test_throws VortexStepMethod.SolveFailure refresh_aero!(sam)
    @test frozen(mode) == before
    @test_logs (:warn, r"main_wing.*did not converge") refresh_aero!(sam; vsm_warn_on_fail = true)
    @test frozen(mode) == before
end

@testset "a run has the forces of its kernel" begin
    kernel_values(sam) = ComposableAWEModels.run_parameters(sam)[6]
    wing_force(sam) = run_value(sam, :wings, 1, :aero_force_b)
    sam = circulation_model()
    init!(sam; prn = false)
    next_step!(sam; dt = 0.01)
    mode = only(sam.aero)
    move!(sam, 2)  # far away, so that one iteration is not enough
    # as after a solve of one wing, before that of the next one fails
    force = wing_force(sam)
    mode.v_ind .*= 1.1
    mode.vsm_solver.max_iterations = 1
    @test kernel_values(sam)[1:3, :] != mode.v_ind
    @test_throws VortexStepMethod.SolveFailure refresh_aero!(sam)
    @test kernel_values(sam)[1:3, :] == mode.v_ind
    changed_force = wing_force(sam)
    @test !isapprox(changed_force, force; rtol = 1e-6)
    sam.loads = nothing
    @test wing_force(sam) ≈ changed_force rtol = 1e-12
    # other coefficients of the VSM act only after another `init!`
    foreach(panel -> panel.cl_interp.itp.coefs .*= 2, mode.vsm_aero.panels)
    sam.loads = nothing
    @test wing_force(sam) ≈ changed_force rtol = 1e-12
end

@testset "a new run" begin
    sam = circulation_model()
    move!(sam, 1)
    refresh_aero!(sam)
    mode = only(sam.aero)
    # it starts without circulation, and `init!` solves the first one, here not for too little wind
    start!(; options...) = init!(sam; prn = false, vsm_min_wind = 100.0, options...)
    start!()
    @test only(sam.aero) === mode
    @test iszero(mode.gamma) && iszero(mode.v_ind) && all(==(0.5), mode.chord_weight)
    init!(sam; prn = false)
    @test !iszero(mode.gamma) && !iszero(mode.v_ind)
    # with another wing in the definition, the sections would be wrong
    sam.definition.points[:te_left].pos_ENU .+= [0.1, 0.0, 0.0]
    @test_throws "use remake_vsm = true" init!(sam; prn = false)
    start!(; remake_vsm = true)
    @test only(sam.aero) !== mode
    @test only(sam.aero).section_te_offset != mode.section_te_offset
    # with other settings
    only(sam.vsm_set.wings).n_panels = 20
    start!(; remake_vsm = true)
    @test length(only(sam.aero).gamma) == 20
    # with another model for the wing
    sam.aero[1] = ContinuousAero()
    @test_throws "call init! first" refresh_aero!(sam)
    @test_throws "call init! again" next_step!(sam; dt = 0.05)
    start!()
    @test length(only(sam.aero).gamma) == 20
end
nothing
