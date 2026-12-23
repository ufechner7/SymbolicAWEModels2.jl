# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# Read and change the settings of sim_saddle, `solver` and `grid`, in data/gui.yml. If that file
# does not exist, it is created from data/gui.yml.default. It is handled as text, not with YAML.jl,
# to keep its comments.

gui_file() = joinpath(dirname(@__DIR__), "data", "gui.yml")

"""The text of the settings `file`, which is created from its default if it does not exist."""
function read_gui(file)
    isfile(file) || write(file, read("$file.default"))
    return read(file, String)
end

gui_pattern(key) = Regex("^(\\s+$key:[ \\t]*)([^\\s#]+)", "m")

"""The value of `key` in the settings `file`, as a string."""
function gui_setting(key, file = gui_file())
    found = match(gui_pattern(key), read_gui(file))
    found === nothing && error("$file: gui has no $key")
    return String(found[2])
end

"""Set `key` in the settings `file` to `value`."""
function set_gui_setting(key, value, file = gui_file())
    gui_setting(key, file)  # an error if there is no such key
    write(file, replace(read_gui(file), gui_pattern(key) => SubstitutionString("\\g<1>$value")))
    return nothing
end
