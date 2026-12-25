# Copyright (c) 2026 Bart van de Lint, Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The wing of the vortex step method (VSM) for `ContinuousAero`: read from the files of the project, brought into the frame
# of the wing and onto its struts. The steps and their order are those of SymbolicAWEModels.jl, so that both have the same
# sections. So far only the geometry: the circulation and the forces are not calculated yet, see `check_forces`.

"""
What a wing with [`ContinuousAero`](@ref) has of VortexStepMethod.jl, and where its sections are. A strut is the line
from the leading to the trailing edge point (LE, TE) of a station. Section `s` lies on the straight line between two
struts, at `section_left_weight[s]` × strut `section_left_strut[s]` + the rest × the next one, plus the offsets of its
edges for the billowing of the canopy, which are fixed in the frame of the wing.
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
end

"""
    ContinuousAero()

The aerodynamics of the vortex step method for a wing of points, as in SymbolicAWEModels.jl. Each station is a strut with a
leading and a trailing edge point, from +y to -y in the frame of the wing. The VSM settings must have the
`spanwise_panel_distribution` `BILLOWING`. `sam.aero[w]` of a run has the `vsm_wing`, `vsm_aero` and `vsm_solver` of
VortexStepMethod.jl.

So far a model has only the geometry of such a wing: [`init!`](@ref) is an error.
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
    stations = [station for station in definition.spanwise_stations if station.wing == w]
    vsm_wing = create_vsm_wing(wing, set, vsm_set)
    vsm_aero = VortexStepMethod.BodyAerodynamics([vsm_wing])
    vsm_solver = build_vsm_solver(vsm_aero, vsm_set, length(stations))
    # the initial pose of the wing
    positions = KiteGeometry.Positions(definition.points)
    R_b_to_w, origin = KiteGeometry.wing_frame(positions, wing_frame_points(wing))
    points_b = [SVector{3, Float64}(R_b_to_w' * (position - origin)) for position in positions]
    wing_segments = identify_wing_segments(stations, points_b)
    move_sections_to_body!(vsm_wing, wing, R_b_to_w, origin)
    match_sections_to_struts!(vsm_wing, wing, wing_segments, points_b)
    VortexStepMethod.reinit!(vsm_aero)
    return ContinuousAero(VSMEngine(vsm_wing, vsm_aero, vsm_solver, wing_segments, something(wing.aero_scale_chord, 0.0),
                                    build_section_interp(vsm_wing)...))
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
        getproperty(vsm_set.solver_settings, option) &&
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
        file = joinpath(get_data_path(), basename(file))
    end
    settings.geometry_file = file
    return VortexStepMethod.Wing(vsm_set; sort_sections = false)
end

"""The solver of the VSM for a wing with this number of struts."""
build_vsm_solver(vsm_aero::VortexStepMethod.BodyAerodynamics{P}, vsm_set, n_struts) where {P} =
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
    left, weight = Int.(vsm_wing.refined_section_left_idx), Float64.(vsm_wing.refined_section_weight)
    if !(length(left) == length(weight) == n)
        n_struts == n || error("the VSM gave no place between the struts for its $n sections")
        # each section is a strut
        left, weight = min.(1:n, n - 1), Float64.((1:n) .< n)
    end
    offsets(edge) = stack(1:n) do s
        a, b = getproperty(struts[left[s]], edge), getproperty(struts[left[s] + 1], edge)
        getproperty(sections[s], edge) - (weight[s] * a + (1 - weight[s]) * b)
    end
    return left, weight, Matrix{Float64}(offsets(:LE_point)), Matrix{Float64}(offsets(:TE_point))
end

"""An error if the forces of a wing of `sam` cannot be calculated yet."""
function check_forces(sam)
    for (wing, mode) in zip(sam.definition.wings, sam.aero)
        mode isa ContinuousAero &&
            error("wing $(wing.name): a model with ContinuousAero has only its geometry so far, its forces are not " *
                  "supported yet")
    end
    return nothing
end
