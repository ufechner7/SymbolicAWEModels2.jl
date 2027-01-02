# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The four-point kite KPS4 on its tether. The twist of the plates at its tips steers it to the left, to the right and
# back, while the brake holds the winch. Then the brake is released, and the kite pulls out the tether.
#
#     bin/run_julia examples/kite.jl
#
# A log in the format of KiteUtils.jl is saved to output/kite.arrow. Read it with `load_log`, or plot it with plot_kite.jl.
# Its metadata contains a `description` of the test case, and the `lines` between the points.
# The solver is that of the setting solver in data/gui.yml, see select_solver of the menu; the tolerance and all other
# settings are in data/kps4. The kite is in kite_model.jl, the simulation in fly_kite.jl; kite_saw.jl runs it with
# SymbolicAWEModels.jl.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

start_time = time()  # after activating the project
using ComposableAWEModels
include("gui_settings.jl")

set_data_path(joinpath(dirname(@__DIR__), "data", "kps4"))
package, model_options, log_name = ComposableAWEModels, (;), "kite"
solver = gui_setting("solver")
include("fly_kite.jl")
