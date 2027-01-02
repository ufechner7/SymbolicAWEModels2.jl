# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# A mass on a tether from a winch above it, in the wind. The motor of the winch first pulls less than the mass, so that it
# reels out, then more, so that it reels in, and at the end the brake holds the tether.
#
#     bin/run_julia examples/winch.jl
#
# A log in the format of KiteUtils.jl is saved to output/winch.arrow. Read it with `load_log`, or plot it with
# plot_winch.jl. Its metadata contains a `description` of the test case, which the plot shows.
# The solver is that of the setting solver in data/gui.yml, see select_solver of the menu; the tolerance and all other
# settings are in data/winch. The simulation is in fly_winch.jl; winch_saw.jl runs it with SymbolicAWEModels.jl.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

start_time = time()  # after activating the project
using ComposableAWEModels
include("gui_settings.jl")

set_data_path(joinpath(dirname(@__DIR__), "data", "winch"))
package, model_options, log_name = ComposableAWEModels, (;), "winch"
solver = gui_setting("solver")
include("fly_winch.jl")
