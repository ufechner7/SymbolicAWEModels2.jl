# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Replay a log in a figure, for plot_hanging_line.jl, plot_pulley.jl, plot_winch.jl and kite_figure.jl, which load GLMakie first.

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
