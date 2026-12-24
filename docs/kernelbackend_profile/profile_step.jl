# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Profile a simulation step of the V3 kite with the KernelBackend of SymbolicAWEModels.jl, see README.md.
#
#     julia +1.13 -t 1 --project=<checkout of V3Kite.jl> profile_step.jl [project] [analytic_jacobian]
#
# project: system_psm.yaml (particle wing) or system_beam.yaml (beam wing)
# analytic_jacobian: true, false, or default for that of the project

using V3Kite, SymbolicAWEModels, Profile, Printf, LinearAlgebra, SparseArrays, Statistics
BLAS.set_num_threads(1)
project = get(ARGS, 1, "system_psm.yaml")
analytic = get(ARGS, 2, "true")

# a copy of the data, so that the checkout stays unchanged
data_path = joinpath(mktempdir(), "data")
mkpath(data_path)
for name in readdir(v3_data_path())
    startswith(name, r"tmp_|fig8|v3kite_example") && continue  # large logs
    cp(joinpath(v3_data_path(), name), joinpath(data_path, name))
end

kite_set = load_kite(project; data_path)
analytic == "default" || (kite_set.analytic_jacobian = parse(Bool, analytic))
kite_set.remake_model = false
sam, sys = build_v3_model(project; data_path, kite_set)
integ = sam.integrator
s = integ.stats
dt = 0.05
const T0 = Ref(0.0)  # slow sinusoidal steering, so that the kite keeps moving
steps!(n) = for _ in 1:n
    T0[] += dt
    V3Kite.set_steering!(sys, 0.05 * sinpi(2 * T0[] / 10), kite_set.geom)
    sim_step!(sam; set_values = [0.0], dt, vsm_interval = kite_set.vsm_interval) || error("step failed")
end
steps!(300)  # warm up
println("$project, analytic_jacobian = $analytic: $(length(integ.u)) states, ",
        "$(nnz(integ.f.jac_prototype)) stored entries in the Jacobian, vsm_interval $(kite_set.vsm_interval)")

# The sampled profile. The first matching group, in this order, takes the sample
groups = [
 "VSM aero" => r"refresh_aero!",
 "state getter" => r"update_run_state!",
 "param sync" => r"sync_params!|sync_aero_params!",
 "KLU analyze (symbolic)" => r"klu_(l_)?analyze",
 "KLU factor/refactor" => r"klu_(l_)?(re)?factor|klu!",
 "KLU solve" => r"klu_(l_)?t?solve",
 "Jacobian" => r"kernel_backend/jacobian.jl|calc_J|jacobian!|SparseMatrixColorings|DifferentiationInterface",
 "zero reduction" => r"sparse_reduction|dropzeros",
 "linear solver, other" => r"LinearSolve/",
 "W assembly" => r"jacobian2W|calc_W|update_W",
 "RHS" => r"kernel_backend/runtime.jl",
 "integrator, other" => r"OrdinaryDiffEq",
]
Profile.init(n=2*10^7, delay=0.001)
Profile.clear(); nprof = 0; t0 = time()
c0 = (s.nf, s.njacs, s.nw, s.nsolve, s.naccept, s.nreject, s.nnonliniter)
@profile while time() - t0 < 20; steps!(5); global nprof += 5; end
wall = 1e6*(time() - t0)/nprof
c = round.(((s.nf, s.njacs, s.nw, s.nsolve, s.naccept, s.nreject, s.nnonliniter) .- c0) ./ nprof; digits=2)
@printf("PROFILED %d steps of 50 ms, %.0f us each (sampling included)\n", nprof, wall)
println("  per step: nf $(c[1]) njacs $(c[2]) nw $(c[3]) nsolve $(c[4]) accepted $(c[5]) rejected $(c[6]) newton $(c[7])"); flush(stdout)
data, lidict = Profile.retrieve(; include_meta=false)
const NG = length(groups)
# per address: the groups it matches (one bit each), and if it is in steps!
info = Dict{UInt64,Tuple{Int,Bool}}()
function ipinfo(ip)
    get!(info, ip) do
        bits = 0; inside = false
        for l in lidict[ip]
            str = string(l.func, " ", l.file)
            inside |= l.func === Symbol("steps!")
            for g in 1:NG; occursin(groups[g][2], str) && (bits |= 1 << (g-1)); end
        end
        (bits, inside)
    end
end
function tally(data)
    counts = zeros(Int, NG+1); total = 0; start = 1
    for i in eachindex(data)
        data[i] == 0 || continue
        bits = 0; inside = false
        for k in start:i-1; b, s = ipinfo(data[k]); bits |= b; inside |= s; end
        if inside
            g = bits == 0 ? NG+1 : trailing_zeros(bits)+1
            counts[g] += 1; total += 1
        end
        start = i+1
    end
    return counts, total
end
counts, total = tally(data)
println("samples in steps!: $total")
for (g, n) in enumerate(counts)
    @printf("  %-26s %5.1f %% %8.0f us\n", g > NG ? "other" : groups[g][1], 100n/total, wall*n/total)
end

# Single calls
u = copy(integ.u); du = similar(u); p = integ.p; tt = integ.t; f = integ.f
f.f(du, u, p, tt)
@printf("right-hand side: %.1f us\n", 1e6minimum(@elapsed(f.f(du, u, p, tt)) for _ in 1:2000))
f.jac === nothing && exit()

J = copy(f.jac_prototype)
jacobians!(n) = for _ in 1:n; f.jac(J, u, p, tt); end
jacobians!(5)
@printf("Jacobian: %.0f us\n", 1e6minimum(@elapsed(jacobians!(1)) for _ in 1:200))

# The parts of the analytical Jacobian
parts = [:fill_blocks!, :gather_blocks!, :block_product!, :store_jacobian!, :clear_columns!]
Profile.clear(); t0 = time()
@profile while time() - t0 < 8; jacobians!(5); end
data, lidict = Profile.retrieve(; include_meta=false)
function tally_jacobian(data)
    hits = Dict{String,Int}(); total = 0; start = 1
    for i in eachindex(data)
        data[i] == 0 || continue
        names = Set{Symbol}(l.func for ip in @view(data[start:i-1]) for l in lidict[ip])
        start = i + 1
        :jacobians! in names || continue
        total += 1
        phase = :settle_outputs! in names ? "sweep: " : :compose_derivatives! in names ? "compose: " : ""
        k = findfirst(in(names), parts)
        key = phase * (k === nothing ? "other" : string(parts[k]))
        hits[key] = get(hits, key, 0) + 1
    end
    return hits, total
end
hits, total = tally_jacobian(data)
for (key, n) in sort(collect(hits); by = last, rev = true)
    @printf("  %-26s %5.1f %%\n", key, 100n / total)
end
