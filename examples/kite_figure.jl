# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The figure of plot_kite.jl, plot_2plate_kite.jl and plot_reposition.jl, which load GLMakie first.

include("replay.jl")

"""A figure of the `log` of a kite: the numbers of its points are `kite`, that of the control unit `kcu` and that of the ground
station `ground`; the other points are those of the tether. After the points come the four corners of each plate or panel, and
the origin of the wing. The metadata has the `lines` between the points and the `description`. `last_curve` is a function of the
states for the lowest diagram, with its label. `script` is the name of the script that made the log."""
function plot_run(log, script; kite = 2:6, kcu = 2, ground = 1,
                  last_curve = "tether length [m]" => states -> first.(states.l_tether))
    states, info = log.syslog, log.metadata
    haskey(info, "lines") || error("the log $(log.name) has no lines between the points: run $script again")
    pairs = [parse.(Int, split(ends)) for ends in split(info["lines"], ";")]
    times = states.time
    n_points = maximum(maximum, pairs)
    plates = [(n_points + 4k - 3):(n_points + 4k) for k in 1:(length(states.X[1]) - n_points - 1) ÷ 4]
    kite_lines, tether_lines = filter(issubset(kite), pairs), filter(!issubset(kite), pairs)
    point(row, i) = Point3f(states.X[row][i], states.Y[row][i], states.Z[row][i])
    ends(row, pairs) = [point(row, i) for line in pairs for i in line]
    corners(row, plates) = [point(row, i) for plate in plates for i in plate]
    faces = reduce(vcat, [[4k-3 4k-2 4k-1; 4k-3 4k-1 4k] for k in eachindex(plates)])

    fig = Figure(size = (1400, 950))
    row = add_replay_controls!(fig, fig[5, 1], times)
    left = GridLayout(fig[1:4, 1])
    ax = Axis3(left[1, 1]; aspect = :data, azimuth = -0.8pi, elevation = 0.12pi, protrusions = (60, 30, 60, 10),
               xlabel = "x [m]", ylabel = "y [m]", zlabel = "z [m]", title = "The kite on its tether")
    close = Axis3(left[2, 1]; aspect = :data, azimuth = -0.8pi, elevation = 0.12pi, protrusions = 0, viewmode = :fit,
                  title = "The kite, enlarged")
    hidedecorations!(close)
    rowsize!(left, 2, Relative(0.4))
    lines!(ax, [point(i, kcu) for i in eachindex(times)]; color = (:black, 0.35), linewidth = 1)
    linesegments!(ax, @lift(ends($row, tether_lines)); color = :dodgerblue, linewidth = 2)
    scatter!(ax, @lift(unique(ends($row, tether_lines))); color = :dodgerblue, markersize = 7, overdraw = true)
    scatter!(ax, point(1, ground); color = :firebrick, markersize = 14, overdraw = true)
    # the enlarged kite moves with its control unit, so that it stays in the middle
    for (axis, origin) in ((ax, row -> Point3f(0)), (close, row -> point(row, kcu)))
        shifted(row, positions) = positions .- origin(row)
        linesegments!(axis, @lift(shifted($row, ends($row, kite_lines))); color = :gray40, linewidth = 2)
        mesh!(axis, @lift(shifted($row, corners($row, plates))), faces; color = :seagreen, shading = NoShading)
        scatter!(axis, @lift(shifted($row, [point($row, kcu)])); color = :black, markersize = 9, overdraw = true)
    end
    all_points = [point(i, k) for i in eachindex(times) for k in 1:n_points]
    around = [corner - point(i, kcu) for i in eachindex(times) for corner in corners(i, plates)]
    push!(around, Point3f(0))  # the control unit
    for (axis, shown, margin) in ((ax, all_points, 5), (close, around, 0.5)),
        (k, set!) in enumerate((xlims!, ylims!, zlims!))
        low, high = extrema(p -> p[k], shown)
        set!(axis, low - margin, high + margin)
    end

    height = [states.Z[i][kcu] for i in eachindex(times)]
    curves = [("height [m]", [height], [""]),
              ("angle [°]", [rad2deg.(states.azimuth), rad2deg.(states.heading)], ["azimuth", "heading"]),
              ("force [N]", [first.(states.winch_force)], [""]), (first(last_curve), [last(last_curve)(states)], [""])]
    axes = map(enumerate(curves)) do (k, (ylabel, values, labels))
        axis = Axis(fig[k, 2]; ylabel, xlabel = k == length(curves) ? "time [s]" : "")
        for (y, label, color) in zip(values, labels, (:dodgerblue, :darkorange))
            lines!(axis, times, y; color, label)
        end
        length(values) > 1 && axislegend(axis; position = :rb, orientation = :horizontal)
        vlines!(axis, @lift(times[$row]); color = (:black, 0.5), linestyle = :dash)
        axis
    end
    linkxaxes!(axes...)
    description = get(info, "description", "This log has no description. Run $script again to add it.")
    Box(fig[5, 2]; color = (:black, 0.03), strokecolor = :gray, cornerradius = 4)
    Label(fig[5, 2], description; justification = :left, halign = :left, padding = (12, 12, 8, 8))
    colsize!(fig.layout, 2, Relative(0.55))
    return fig, row
end
