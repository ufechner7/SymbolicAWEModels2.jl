# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The forces on the wing of the V3 kite, with 72 panels on 10 struts, must be those of SymbolicAWEModels.jl at the same state.
# Its files in test/data/v3_kite are from V3Kite.jl, see the README.md there.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using LinearAlgebra, ComposableAWEModels, Test
using ComposableAWEModels: point_kernel, refresh_aero!

@isdefined(two_plate_kite) || include(joinpath(@__DIR__, "two_plate_kite.jl"))  # for move!
@isdefined(vsm_kite_model) || include(joinpath(dirname(@__DIR__), "examples", "vsm_kite_model.jl"))

# from SymbolicAWEModels.jl, commit 492d79b4, with VortexStepMethod.jl 6.1.0 and the KernelBackend: the `aero_force` [N] of the
# points 2 to 21, which are those of the wing, at the states of `move!`, with the induced velocity of the solve at the same
# state. The second solve starts from the result of the first one.
const V3_FORCES = [
    [[3.797310496895798, -16.47630522308316, 3.2861077330552897],
     [0.8262415872131897, -3.4922996264553654, 0.9905681840539374],
     [13.943069256669082, 56.874398007015486, 49.634991152622945],
     [5.705709772842928, 30.701595426444307, 25.8705391627357],
     [33.66752244528041, 184.00667609363362, 257.2049472155797],
     [18.243598047649865, 93.49683472167018, 128.21781650465996],
     [60.30685495439414, 167.75775277714317, 487.70547669430175],
     [35.318917184845766, 80.24411737949303, 233.06931149759185],
     [78.40719063017973, 55.843927440360936, 566.8347143403532],
     [56.60008099701532, 30.549039764181398, 314.32931602909855],
     [75.12550067089468, -50.90641534822873, 549.9125328131308],
     [58.73376950854796, -30.79257191059571, 323.7471745267233],
     [53.036604868473425, -172.38242615435666, 512.2097615597122],
     [42.93901092524295, -96.38129708936756, 284.33192063505277],
     [18.16773838072223, -309.4236085993361, 413.9903143809964],
     [15.131485852799955, -141.71322860476593, 189.64007350409403],
     [-8.11905740576184, -213.47569815692773, 138.02218932294124],
     [-1.8652202798809396, -98.82918830645613, 62.18179457971802],
     [-5.254760823258431, -32.16049811179862, 5.761688327303731],
     [-3.511717024827632, -20.07025611384113, 2.4470561722470467]],
    [[-0.26104933721367507, 4.936452937173355, 3.899863985761764],
     [-1.2822502103633977, 7.772718614769078, 1.290448354059464],
     [8.043304896505933, 122.37839388516274, 83.00135841109618],
     [3.496998801975385, 64.06532158993433, 41.777648063971604],
     [28.629669989914206, 235.82428311479174, 326.5314407278881],
     [16.710784907561496, 117.10149339646962, 159.59113498661225],
     [58.02330472019334, 191.23560362755924, 555.8422725560658],
     [34.07713125798833, 90.41752464557302, 259.72093709550086],
     [82.33791135187971, 65.89814576675428, 680.915058941927],
     [50.18759697119128, 32.19762586029055, 328.19144431529224],
     [80.68208610163754, -62.87287163739824, 681.3511386666373],
     [49.30772133911019, -30.381514727078088, 328.23861584446666],
     [58.952093650624924, -187.94687273093717, 557.2611319927952],
     [34.507215331020376, -89.48274588251492, 261.8220739743304],
     [33.38508496363168, -241.74987166265325, 332.3020760380439],
     [19.262807748780435, -118.84305474474772, 161.4338774573353],
     [11.324544913478471, -122.80971607334519, 90.75206976384244],
     [5.093591647731082, -63.77214627099614, 45.50439802351259],
     [2.4851968366140267, 0.6196391482275194, 4.702438086482695],
     [-0.4745761890407036, -5.754306228601257, 1.6397493778601515]],
]

@testset "the forces of the V3 kite are those of SymbolicAWEModels.jl" begin
    set_data_path(joinpath(@__DIR__, "data", "v3_kite"))
    # without a warning, such as for a missing file with polars
    parts = @test_logs min_level = Base.CoreLogging.Warn vsm_kite_model(ComposableAWEModels, "v3")
    (; set, definition, transforms, vsm_set, aero) = parts
    sam = @test_logs min_level = Base.CoreLogging.Warn SymbolicAWEModel(set, definition; transforms, vsm_set, aero)
    wings = point_kernel(sam).panel_wings
    @test length(wings.tables) == 72
    @test sort(wings.points) == 2:21
    @test extrema(range -> length(range) ÷ 2, wings.ranges) == (2, 3)  # some panels are on both sides of a strut
    # The original has an approximation of exp in the density of the air. Correct only this.
    approximate_exp(x) = (1 + x / 1024)^1024
    for (n, expected) in enumerate(V3_FORCES)
        move!(sam, n)
        refresh_aero!(sam)
        for (i, reference) in zip(2:21, expected)
            x = -(run_value(sam, :points, i, :pos_w)[3] + set.height_gnd) / 8550
            # up to 1e-9, because the correction is for the height of the point, but a panel has the mean density of its struts
            @test run_value(sam, :points, i, :aero_force) ≈ reference * exp(x) / approximate_exp(x) rtol = 2e-9
        end
        @test all(iszero, run_value(sam, :points, i, :aero_force) for i in eachindex(definition.points) if !(i in 2:21))
    end
end
nothing
