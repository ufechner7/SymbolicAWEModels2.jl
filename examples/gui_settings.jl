# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Read and change the settings of sim_saddle, `solver` (also of sim_winch), `grid`, `prestretch`, `dyneema`, `tolerance`,
# `v_wind`, `wind_interval` and `runs`, `saw_tolerance` of sim_saw, and `casadi_tolerance` of sim_casadi, in data/gui.yml.
# If that file does not exist, it is created from data/gui.yml.default, and settings that it lacks
# are added from there. It is handled as text, not with YAML.jl, to keep its comments.

gui_file() = joinpath(dirname(@__DIR__), "data", "gui.yml")

gui_pattern(key) = Regex("^(\\s+$key:[ \\t]*)([^\\s#]+)", "m")

"""The text of the settings `file`. It is created from its default if it does not exist, and gets
the settings of the default that it lacks, such as those added in a newer version."""
function read_gui(file)
    default = "$file.default"
    isfile(file) || write(file, read(default))
    text = read(file, String)
    for line in eachline(default)
        key = match(r"^\s+(\w+):", line)
        (key === nothing || occursin(gui_pattern(key[1]), text)) && continue
        text = "$(rstrip(text))\n$line\n"
        write(file, text)
    end
    return text
end

"""The value of `key` in the settings `file`, as a string."""
function gui_setting(key, file = gui_file())
    found = match(gui_pattern(key), read_gui(file))
    found === nothing && error("$file: gui has no $key")
    return String(found[2])
end

"""The tolerance of the setting `key`, saw_tolerance or casadi_tolerance: that of the setting tolerance if
it is `same`."""
function own_tolerance(key, file = gui_file())
    value = gui_setting(key, file)
    return parse(Float64, value == "same" ? gui_setting("tolerance", file) : value)
end

"""Set `key` in the settings `file` to `value`."""
function set_gui_setting(key, value, file = gui_file())
    gui_setting(key, file)  # an error if there is no such key
    write(file, replace(read_gui(file), gui_pattern(key) => SubstitutionString("\\g<1>$value")))
    return nothing
end

"""Replace the settings `file` by its default."""
function reset_gui(file = gui_file())
    write(file, read("$file.default"))
    return nothing
end
