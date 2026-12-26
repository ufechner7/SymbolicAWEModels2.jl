# Copyright (c) 2026 Bart van de Lint, Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The wing of the vortex step method (VSM) for `ContinuousAero`: read from the files of the project, brought into the frame
# of the wing and onto its struts, and its circulation. The steps and their order are those of SymbolicAWEModels.jl, so that
# both have the same sections and circulation. The forces follow from them in panels.jl.

"""
What a wing with [`ContinuousAero`](@ref) has of VortexStepMethod.jl, and where its sections are. A strut is the line
from the leading to the trailing edge point (LE, TE) of a station. Section `s` lies on the straight line between two
struts, at `section_left_weight[s]` × strut `section_left_strut[s]` + the rest × the next one, plus the offsets of its
edges for the billowing of the canopy, which are fixed in the frame of the wing.

The last three fields are the results of the last solve, see [`refresh_aero!`](@ref). In between they do not change.
"""
struct VSMEngine{W, A, S}
    vsm_wing::W
    vsm_aero::A
    vsm_solver::S
    wing_segments::Vector{Tuple{Int, Int}}  # the LE and the TE point of each strut
    aero_scale_chord::Float64               # the forces are multiplied by 1 + this
    section_left_strut::Vector{Int}
    section_left_weight::Vector{Float64}
    section_le_offset::Matrix{Float64}      # 3 × sections [m]
    section_te_offset::Matrix{Float64}      # 3 × sections [m]
    strut_points::Vector{SVector{3, Float64}}  # the LE and the TE of each strut in the definition, in the wing frame [m]
    gamma::Vector{Float64}                  # the circulation of each panel [m²/s], with which the next solve starts
    v_ind::Matrix{Float64}                  # 3 × panels: the induced velocity in the frame of the wing [m/s]
    chord_weight::Vector{Float64}           # of the first section of each panel in the direction of its chord
end

"""
    ContinuousAero()

The aerodynamics of the vortex step method for a wing of points, as in SymbolicAWEModels.jl. Each station is a strut with a
leading and a trailing edge point, from +y to -y in the frame of the wing. The VSM settings must have the
`spanwise_panel_distribution` `BILLOWING`. `sam.aero[w]` of a run has the `vsm_wing`, `vsm_aero` and `vsm_solver` of
VortexStepMethod.jl.

The circulation of the panels is solved by [`refresh_aero!`](@ref) every few steps. In between, the induced velocity stays,
and the forces follow the motion of the points: the panel forces of the VSM, from its coefficients at the present angles.
"""
struct ContinuousAero{E <: Union{Nothing, VSMEngine}} <: AbstractAeroModel
    engine::E  # nothing: only the choice of this model for a wing, or a model without settings
end
ContinuousAero() = ContinuousAero(nothing)

function Base.getproperty(mode::ContinuousAero, name::Symbol)
    engine = getfield(mode, :engine)
    name === :engine && return engine
    engine === nothing && error("ContinuousAero has a $name only in a SymbolicAWEModel with settings")
    return getproperty(engine, name)
end
Base.propertynames(mode::ContinuousAero) =
    mode.engine === nothing ? (:engine,) : (:engine, propertynames(mode.engine)...)

"""The path of the file that the project file names as `entry` of its block `system`, `nothing` if it names none."""
function project_file(entry)
    project = joinpath(get_data_path(), KiteUtils.PROJECT)
    isfile(project) || return nothing
    entries = get(YAML.load_file(project), "system", nothing)
    entries isa AbstractDict && haskey(entries, entry) || return nothing
    return joinpath(dirname(project), entries[entry])
end

"""`vsm_set`, or the settings that the project file names as `vsm_settings` if a wing of a run needs them."""
function model_vsm_set(vsm_set, aero, set)
    vsm_set === nothing || return vsm_set
    set !== nothing && any(mode -> mode isa ContinuousAero, aero) || return nothing
    path = project_file("vsm_settings")
    return path === nothing ? nothing : VortexStepMethod.VSMSettings(path; data_prefix = false)
end

"""The aerodynamic model `mode` of wing `w` for a run: one with [`ContinuousAero`](@ref) gets its own [`VSMEngine`](@ref)."""
with_engine(mode::AbstractAeroModel, _definition, _w, _set, _vsm_set) = mode
function with_engine(::ContinuousAero, definition, w, set, vsm_set)
    set === nothing && return ContinuousAero()
    wing = definition.wings[w]
    vsm_set === nothing && error("wing $(wing.name): ContinuousAero needs a vsm_set, or a project file that names its " *
                                 "vsm_settings")
    check_vsm_settings(wing, vsm_set)
    stations = wing_stations(definition, w)
    vsm_wing = create_vsm_wing(wing, set, vsm_set)
    vsm_aero = VortexStepMethod.BodyAerodynamics([vsm_wing])
    vsm_solver = build_vsm_solver(vsm_aero, vsm_set, length(stations))
    R_b_to_w, origin = initial_pose(definition, w)
    points_b = initial_points_b(definition, w)
    wing_segments = identify_wing_segments(stations, points_b)
    move_sections_to_body!(vsm_wing, wing, R_b_to_w, origin)
    match_sections_to_struts!(vsm_wing, wing, wing_segments, points_b)
    VortexStepMethod.reinit!(vsm_aero)
    n = length(vsm_aero.panels)
    return ContinuousAero(VSMEngine(vsm_wing, vsm_aero, vsm_solver, wing_segments, something(wing.model.aero_scale_chord, 0.0),
                                    build_section_interp(vsm_wing)..., strut_points(wing_segments, points_b), zeros(n),
                                    zeros(3, n), fill(0.5, n)))
end

"""The stations of wing `w`."""
wing_stations(definition, w) = [station for station in definition.spanwise_stations if station.wing == w]

"""The rotation matrix of wing `w` from its own frame to that of the world in the definition, and its origin [m]."""
initial_pose(definition, w) =
    KiteGeometry.wing_frame(KiteGeometry.Positions(definition.points), wing_frame_points(definition.wings[w]))

"""The positions of all points of the definition in the frame of wing `w` [m]."""
function initial_points_b(definition, w)
    R_b_to_w, origin = initial_pose(definition, w)
    return [SVector{3, Float64}(R_b_to_w' * (position - origin)) for position in KiteGeometry.Positions(definition.points)]
end

strut_points(wing_segments, points_b) = [points_b[i] for segment in wing_segments for i in segment]

"""Prepare the engines of `sam` for a new run, without circulation. With `remake_vsm`, or if there is none yet, make them
from the files and the settings. An error if a wing has changed since then, because its sections would be wrong."""
function start_engines!(sam, remake_vsm)
    (; definition, set, aero) = sam
    any(mode -> mode isa ContinuousAero, aero) || return nothing
    sam.vsm_set = model_vsm_set(sam.vsm_set, aero, set)
    for (w, mode) in enumerate(aero)
        mode isa ContinuousAero || continue
        if remake_vsm || mode.engine === nothing
            aero[w] = with_engine(mode, definition, w, set, sam.vsm_set)
            continue
        end
        wing, points_b = definition.wings[w], initial_points_b(definition, w)
        segments = identify_wing_segments(wing_stations(definition, w), points_b)
        segments == mode.wing_segments && something(wing.model.aero_scale_chord, 0.0) == mode.aero_scale_chord &&
            isapprox(strut_points(segments, points_b), mode.strut_points; rtol = 0, atol = 1e-8) ||
            error("init!: the wing $(wing.name) has changed, use remake_vsm = true")
        fill!(mode.gamma, 0.0)
        fill!(mode.v_ind, 0.0)
        fill!(mode.chord_weight, 0.5)
    end
    return nothing
end

"""
    refresh_aero!(sam::SymbolicAWEModel; vsm_min_wind = 0.5, vsm_warn_on_fail = false)

Solve the circulation of each wing with [`ContinuousAero`](@ref) at the present state of `sam`, starting from the last one,
and keep the induced velocity `v_ind` and the `chord_weight` of its panels until the next call. [`init!`](@ref) and
[`next_step!`](@ref) call it. If the apparent wind of the wing is less than `vsm_min_wind` [m/s], the induced velocity is
set to zero instead. A solve that fails is an error, or with `vsm_warn_on_fail` a warning, and then the last values stay.
Before the first call, the induced velocity is zero.
"""
function refresh_aero!(sam; vsm_min_wind = 0.5, vsm_warn_on_fail = false)
    any(mode -> mode isa ContinuousAero, sam.aero) || return nothing
    try
        for (w, mode) in enumerate(sam.aero)
            mode isa ContinuousAero && refresh_wing!(sam, w, vsm_min_wind, vsm_warn_on_fail)
        end
    finally
        write_panels!(sam)  # also after an error: the wings before that one have new values
    end
    return nothing
end

"""Solve the circulation of wing `w` for [`refresh_aero!`](@ref)."""
function refresh_wing!(sam, w, min_wind, warn_on_fail)
    (; name) = sam.definition.wings[w]
    engine = running_engine(sam, w)
    try
        solve_circulation!(engine, sam, w, min_wind)
    catch failure
        warn_on_fail && failure isa VortexStepMethod.SolveFailure || rethrow()
        @warn "wing $name: $(failure.msg) The last induced velocity stays."
    end
    return nothing
end

"""Solve the circulation of wing `w` of `sam` with its `engine`, see [`refresh_aero!`](@ref)."""
function solve_circulation!(engine, sam, w, min_wind)
    (; vsm_wing, vsm_aero, vsm_solver, wing_segments, gamma, v_ind, chord_weight) = engine
    R_b_to_w, origin = wing_pose(sam, w)
    wind, profile = run_wind(sam)
    apparent_wind(height, velocity) = R_b_to_w' * (SVector{3, Float64}(wind_at(profile, height, wind)) - velocity)
    am = sam.am
    am === nothing && error("$(sam.definition.metadata.name) has no settings, and so no air density")
    vsm_solver.density = calc_rho(am, max(0.0, origin[3]))
    if norm(apparent_wind(origin[3], wing_velocity(sam, w))) < min_wind
        fill!(v_ind, 0.0)
        return nothing
    end
    # the present struts, and between them the sections with the same weights as before
    for (section, (le, te)) in zip(vsm_wing.unrefined_sections, wing_segments)
        section.LE_point .= R_b_to_w' * (point_state(sam, le) - origin)
        section.TE_point .= R_b_to_w' * (point_state(sam, te) - origin)
    end
    check_span_order(vsm_wing, sam.definition.wings[w])
    VortexStepMethod.refine!(vsm_wing; recompute_mapping = false, sort_sections = false)
    VortexStepMethod.reinit!(vsm_aero)
    point_wind_b(i) = apparent_wind(point_state(sam, i)[3], point_state(sam, i; velocity = true))
    strut_winds = [LE_WIND_SHARE * point_wind_b(le) + (1 - LE_WIND_SHARE) * point_wind_b(te) for (le, te) in wing_segments]
    VortexStepMethod.set_va!(vsm_aero, panel_winds(engine, strut_winds))
    # as in the original, without a circulation the settings say where the solver starts
    start = all(iszero, gamma) ? nothing : copy(gamma)
    VortexStepMethod.solve!(vsm_solver, vsm_aero, start; throw_on_fail = true)
    # only now: after an error, the last values stay
    gamma .= vsm_solver.sol.gamma_distribution
    for k in 1:3
        v_ind[k, :] .= view(vsm_aero.AIC, :, :, k) * gamma
    end
    widths = [panel.width for panel in vsm_aero.panels]
    neighbor(i) = checkbounds(Bool, widths, i) ? widths[i] : nothing
    for i in eachindex(chord_weight)
        chord_weight[i] = VortexStepMethod.panel_chord_weight(neighbor(i - 1), widths[i], neighbor(i + 1))
    end
    return nothing
end

"""The share of the leading edge in the apparent wind of a strut. That of the trailing edge is the rest, so this is the wind
at 3/4 of the chord."""
const LE_WIND_SHARE = 0.25

"""The apparent wind of each panel, panels × 3, from that of the struts: the mean of its two sections."""
function panel_winds((; section_left_strut, section_left_weight), strut_winds)
    winds = [weight * strut_winds[left] + (1 - weight) * strut_winds[left + 1]
             for (left, weight) in zip(section_left_strut, section_left_weight)]
    return [(winds[i][k] + winds[i + 1][k]) / 2 for i in 1:length(winds)-1, k in 1:3]
end

"""An error if the `vsm_set` for `wing` has something that is not supported."""
function check_vsm_settings(wing, vsm_set)
    (; name) = wing
    length(vsm_set.wings) == 1 || error("wing $name: the VSM settings must have one wing, not $(length(vsm_set.wings))")
    distribution = only(vsm_set.wings).spanwise_panel_distribution
    distribution == VortexStepMethod.BILLOWING ||
        error("wing $name: ContinuousAero needs the spanwise_panel_distribution BILLOWING in the VSM settings, " *
              "not $distribution")
    # these change the forces of the VSM itself, but not those of `ContinuousAero`
    for option in (:flow_curvature, :correct_aoa, :is_with_viscous_drag_correction, :is_with_attached_trailed_force)
        getproperty(vsm_set.solver_settings, option)::Bool &&
            error("wing $name: $option in the VSM settings is not supported yet")
    end
    return nothing
end

"""The wing of the VSM, from the `geometry_file` of the VSM settings or the `aero_geometry` of the project file."""
function create_vsm_wing(wing, set, vsm_set)
    isfile(joinpath(get_data_path(), set.model)) &&
        error("wing $(wing.name): a wing from the .obj file $(set.model) is not supported yet")
    vsm_set = deepcopy(vsm_set)  # the path below is only for this wing
    settings = only(vsm_set.wings)
    file = settings.geometry_file
    if isempty(file)
        file = project_file("aero_geometry")
        file === nothing && error("wing $(wing.name): neither the VSM settings have a geometry_file, nor names the " *
                                  "project file an aero_geometry")
    elseif !isabspath(file)
        path = joinpath(get_data_path(), file)
        # as in the original, only the name of the file counts if it is not there, such as for "data/kite/aero_geometry.yaml"
        file = isfile(path) ? path : joinpath(get_data_path(), basename(file))
    end
    settings.geometry_file = file
    return VortexStepMethod.Wing(vsm_set; sort_sections = false)
end

"""The solver of the VSM for a wing with this number of struts."""
build_vsm_solver(_vsm_aero::VortexStepMethod.BodyAerodynamics{P}, vsm_set, n_struts) where {P} =
    VortexStepMethod.Solver(P, n_struts; VortexStepMethod.solver_kwargs(vsm_set.solver_settings)...)

"""The LE and the TE point of each of the `stations`: that with the smaller x in the frame of the wing is the LE."""
function identify_wing_segments(stations, points_b)
    chord_position(i) = points_b[i][1]
    return [(Int(argmin(chord_position, station.points)), Int(argmax(chord_position, station.points)))
            for station in stations]
end

"""Bring the sections of `vsm_wing` from the frame of its geometry file into that of the wing with the given pose. The
polars of the final sections can depend on them."""
function move_sections_to_body!(vsm_wing, wing, R_b_to_w, origin)
    R_mesh_to_w = KiteGeometry.quaternion_to_rotation_matrix(wing.Q_KA2ENU)
    origin_mesh = R_mesh_to_w' * (origin - wing.pos_ENU)
    R_b_to_mesh = R_mesh_to_w' * R_b_to_w
    vsm_wing.T_cad_body .= origin_mesh
    vsm_wing.R_cad_body .= R_b_to_mesh
    for sections in (vsm_wing.refined_sections, vsm_wing.non_deformed_sections, vsm_wing.unrefined_sections),
        section in sections

        section.LE_point .= R_b_to_mesh' * (section.LE_point - origin_mesh)
        section.TE_point .= R_b_to_mesh' * (section.TE_point - origin_mesh)
    end
    check_span_order(vsm_wing, wing)
    return nothing
end

"""An error if the sections of `vsm_wing` do not run from +y to -y."""
function check_span_order(vsm_wing, wing)
    sections = vsm_wing.unrefined_sections
    dot(first(sections).LE_point - last(sections).LE_point, vsm_wing.spanwise_direction) >= 0 ||
        error("wing $(wing.name): its aerodynamic sections or its stations run from -y to +y. Order both from +y to -y")
    return nothing
end

"""Replace the sections of `vsm_wing` by one for each strut, with the polars of the section at the same place along the
span, then divide the wing into its panels again."""
function match_sections_to_struts!(vsm_wing, wing, wing_segments, points_b)
    sources = vsm_wing.unrefined_sections
    n, n_struts = length(sources), length(wing_segments)
    n == n_struts || vsm_wing.use_prior_polar ||
        error("wing $(wing.name): it has $n_struts stations, but $n aerodynamic sections. Set use_prior_polar: true in the " *
              "VSM settings to keep the polars of these sections")
    vsm_wing.unrefined_sections = map(enumerate(wing_segments)) do (i, (le, te))
        source = sources[n == n_struts ? i : round(Int, 1 + (i - 1) * (n - 1) / (n_struts - 1))]
        section = VortexStepMethod.Section()
        VortexStepMethod.reinit!(section, points_b[le], points_b[te], source.aero_model, source.aero_data,
                                 source.section_aero)
        section
    end
    vsm_wing.n_unrefined_sections = Int16(n_struts)
    check_span_order(vsm_wing, wing)
    VortexStepMethod.refine!(vsm_wing; recompute_mapping = true, sort_sections = false)
    return nothing
end

"""Where the sections of `vsm_wing` are between its struts: the last four fields of [`VSMEngine`](@ref)."""
function build_section_interp(vsm_wing)
    sections, struts = vsm_wing.refined_sections, vsm_wing.unrefined_sections
    n, n_struts = Int(vsm_wing.n_panels) + 1, length(struts)
    (; refined_section_left_idx, refined_section_weight) = vsm_wing
    # assigned only once, so that the closure below does not box them
    left, weight = if length(refined_section_left_idx) == length(refined_section_weight) == n
        Int.(refined_section_left_idx), Float64.(refined_section_weight)
    else
        n_struts == n || error("the VSM gave no place between the struts for its $n sections")
        min.(1:n, n - 1), Float64.((1:n) .< n)  # each section is a strut
    end
    offsets(edge_point) = stack(1:n) do s
        a, b = edge_point(struts[left[s]]), edge_point(struts[left[s] + 1])
        edge_point(sections[s]) - (weight[s] * a + (1 - weight[s]) * b)
    end
    return left, weight, Matrix{Float64}(offsets(section -> section.LE_point)),
           Matrix{Float64}(offsets(section -> section.TE_point))
end

"""The wings of `sam` with panels for its kernel, `nothing` if there are none."""
function panel_wings(sam)
    used = findall(mode -> mode isa ContinuousAero, sam.aero)
    isempty(used) && return nothing
    points, owners, shares, ranges = Int[], Int[], PanelPoint[], UnitRange{Int}[]
    panels, offsets, tables = UnitRange{Int}[], SMatrix{3, 3, Float64, 9}[], PolarTable[]
    for (w, wing) in enumerate(used)
        engine = running_engine(sam, wing)
        first_point, count = length(points), length(engine.gamma)
        append!(points, Iterators.flatten(engine.wing_segments))
        append!(owners, fill(w, length(points) - first_point))
        push!(panels, length(tables)+1:length(tables)+count)
        for p in 1:count
            first_share = length(shares) + 1
            append!(shares, panel_points(engine, p, first_point))
            push!(ranges, first_share:length(shares))
            push!(offsets, corner_offsets(engine, p))
            push!(tables, polar_table(engine.vsm_wing, engine.vsm_aero.panels[p], sam.definition.wings[wing].name))
        end
    end
    frames = [wing_frame_points(sam.definition.wings[wing]) for wing in used]
    return PanelWings(points, owners, panels, [ref_factors(frame.z_ref_points) for frame in frames],
                      [ref_factors(frame.y_ref_points) for frame in frames],
                      [SVector{3, Float64}(sam.aero[wing].vsm_wing.spanwise_direction) for wing in used],
                      [1 + sam.aero[wing].aero_scale_chord for wing in used], shares, ranges, offsets, tables,
                      panel_values(sam))
end

"""The engine of wing `w` of `sam`, an error if it has none."""
function running_engine(sam, w)
    (; engine) = sam.aero[w]
    engine === nothing && error("wing $(sam.definition.wings[w].name): it has no VSM wing yet, call init! first")
    return engine
end

"""The [`PANEL_ROWS`](@ref) of all panels of `sam`, from the last solve of each wing."""
panel_values(sam) =
    reduce(hcat, [[engine.v_ind; engine.chord_weight'] for engine in
                  (running_engine(sam, w) for (w, mode) in enumerate(sam.aero) if mode isa ContinuousAero)])

"""What panel `p` has to do with the points of the struts on both of its sides, a [`PanelPoint`](@ref) for each. The force
acts at a quarter of the chord, so 3/4 of it are on the leading edge. Each section takes half of it, and its struts share this
with the weights of the section. The numbers of the points start after `first_point`."""
function panel_points((; section_left_strut, section_left_weight), p, first_point)
    # of each strut: its weights in the first and in the second section
    weights = Dict{Int, Vector{Float64}}()
    for side in 1:2
        left, weight = section_left_strut[p + side - 1], section_left_weight[p + side - 1]
        for (strut, share) in ((left, weight), (left + 1, 1 - weight))
            iszero(share) || (get!(() -> zeros(2), weights, strut)[side] += share)
        end
    end
    return [point for strut in sort!(collect(keys(weights))) for point in begin
                a, b = weights[strut]
                le = first_point + 2 * strut - 1
                (PanelPoint(le, SVector(-a, b - a, -a), LE_WIND_SHARE * (a + b) / 2, 0.375 * (a + b), 0.5 * (a + b)),
                 PanelPoint(le + 1, SVector(a, 0.0, b), (1 - LE_WIND_SHARE) * (a + b) / 2, 0.125 * (a + b), -0.5 * (a + b)))
            end]
end

"""The billowing of the corners of panel `p`, see `offsets` of [`PanelWings`](@ref)."""
function corner_offsets((; section_le_offset, section_te_offset), p)
    le(s) = SVector{3}(view(section_le_offset, :, s))
    te(s) = SVector{3}(view(section_te_offset, :, s))
    return hcat(te(p) - le(p), le(p + 1) - le(p), te(p + 1) - le(p))
end

"""A copy of the coefficients of a `panel` of the VSM."""
function polar_table(vsm_wing, panel, name)
    panel.aero_model == VortexStepMethod.POLAR_VECTORS ||
        error("wing $name: ContinuousAero needs sections with the aero model POLAR_VECTORS, not $(panel.aero_model)")
    vsm_wing.remove_nan || error("wing $name: remove_nan: false in the VSM settings is not supported yet")
    (; cl_interp, cd_interp, cm_interp, alpha_ref, alpha_window) = panel
    coefficients = SVector{3, Float64}.(cl_interp.itp.coefs, cd_interp.itp.coefs, cm_interp.itp.coefs)
    window = alpha_window > 0 ? alpha_window : Inf
    return PolarTable(collect(Float64, only(cl_interp.itp.knots)), coefficients, alpha_ref - window, alpha_ref + window)
end

"""Write the results of the last solve into the parameters of the integrator and into the loads."""
function write_panels!(sam)
    sam.integrator === nothing && return nothing
    values = panel_values(sam)
    present = run_parameters(sam)[6]
    size(values) == size(present) || error("the aerodynamic model of a wing has changed, call init! again")
    values == present && return nothing
    present .= values
    (; loads) = sam
    loads === nothing || (loads.wings.panel_values .= values)
    # as in `next_step!`: the multistep methods must not restart
    derivative_discontinuity!(sam.integrator, sam.integrator.alg isa Rodas5P)
    return nothing
end
