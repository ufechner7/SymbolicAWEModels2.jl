# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Replay the last simulation of pulley.jl, seen from the side, with the path of the pulley and of the mass. Beside it
# are the position of the pulley, the length of rope on its two sides and the tensions over the time. The button starts
# and pauses the replay, which runs in real time, and the slider selects a time. Reads output/pulley.arrow, or runs
# pulley.jl if there is no such file.
# The menu runs this script in a new Julia process, for the same reason as plot_saddle.jl.
#
#     bin/run_julia examples/plot_pulley.jl

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using KiteUtils: load_log

log_file = joinpath(dirname(@__DIR__), "output", "pulley.arrow")
isfile(log_file) || include("pulley.jl")

using GLMakie

const ANCHOR_1, ANCHOR_2, PULLEY, MASS = 1:4  # the points in pulley.jl

"""A figure of the `log` of pulley.jl."""
function plot_run(log)
    states = log.syslog
    point(row, i) = Point2f(states.X[row][i], states.Z[row][i])
    fig = Figure(size = (1200, 750))

    ax = Axis(fig[1:3, 1]; aspect = DataAspect(), xlabel = "x [m]", ylabel = "z [m]",
              title = "A pulley on a rope between two anchors")
    for i in (PULLEY, MASS)
        lines!(ax, [point(row, i) for row in eachindex(states.X)]; color = (:black, 0.35), linewidth = 1)
    end
    scatter!(ax, [point(1, ANCHOR_1), point(1, ANCHOR_2)]; color = :firebrick, markersize = 12, label = "anchors")
    row = add_replay_controls!(fig, fig[4, 1], states.time)
    ropes = @lift [point($row, i) for i in (ANCHOR_1, PULLEY, ANCHOR_2, PULLEY, MASS)]
    lines!(ax, ropes; color = :dodgerblue, linewidth = 2)
    scatter!(ax, @lift(point($row, PULLEY)); color = :dodgerblue, markersize = 12, label = "pulley")
    scatter!(ax, @lift(point($row, MASS)); color = :seagreen, markersize = 18, marker = :rect, label = "mass")
    Legend(fig[5, 1], ax; orientation = :horizontal)

    x_axis = Axis(fig[1, 2]; ylabel = "x of the pulley [m]")
    lines!(x_axis, states.time, [x[PULLEY] for x in states.X]; color = :black)

    rope_axis = Axis(fig[2, 2]; ylabel = "rope on the side of [m]")
    lens = [first(len) for len in states.pulley_len]
    lines!(rope_axis, states.time, lens; color = :dodgerblue, label = "anchor 1")
    # at the start, no segment is stretched, so the rope is as long as the distances
    lines!(rope_axis, states.time, rope_length(point) .- lens; color = :darkorange, label = "anchor 2")
    Legend(fig[2, 3], rope_axis)

    force_axis = Axis(fig[3, 2]; ylabel = "tension [N]", xlabel = "time [s]")
    for (k, (label, color)) in enumerate(["anchor 1" => :dodgerblue, "anchor 2" => :darkorange, "mass" => :seagreen])
        lines!(force_axis, states.time, [force[k] for force in states.spring_force]; color, label)
    end
    Legend(fig[3, 3], force_axis)
    linkxaxes!(x_axis, rope_axis, force_axis)
    for axis in (x_axis, rope_axis, force_axis)
        vlines!(axis, @lift(states.time[$row]); color = (:black, 0.5), linestyle = :dash)
    end
    return fig
end

"""Add a button to play and pause, and a slider for the time, at `position` of the figure. Returns the observable row
of the log to show, whose times are `times` [s]."""
function add_replay_controls!(fig, position, times)
    grid = GridLayout(position)
    playing = Observable(false)
    button = Button(grid[1, 1]; label = @lift($playing ? "Pause" : "Play"), width = 80)
    slider = Slider(grid[1, 2]; range = eachindex(times), startvalue = 1)
    row = slider.value
    Label(grid[1, 3], @lift("t = $(rpad(round(times[$row]; digits = 2), 4, '0')) s"); width = 80)

    clock = Ref(float(first(times)))  # the time of the replay, between two rows of the log
    row_at(time) = max(searchsortedlast(times, time), firstindex(times))
    on(row) do selected  # moved by the user: go on from there
        selected == row_at(clock[]) || (clock[] = times[selected])
    end
    on(button.clicks) do _
        if !playing[] && row[] == lastindex(times)  # at the end: play it again
            clock[] = first(times)
            set_close_to!(slider, firstindex(times))
        end
        playing[] = !playing[]
    end
    on(events(fig).tick) do tick  # for each frame of the window
        playing[] || return
        clock[] += tick.delta_time
        set_close_to!(slider, row_at(clock[]))
        row[] == lastindex(times) && (playing[] = false)
    end
    return row
end

"""The length of the rope over the pulley, from the positions `point(row, i)` at the start."""
rope_length(point) = sum(sqrt(sum(abs2, point(1, PULLEY) - point(1, i))) for i in (ANCHOR_1, ANCHOR_2))

fig = plot_run(load_log(log_file))
screen = display(fig)
isinteractive() || wait(screen)  # a script would close the window at its end
nothing
