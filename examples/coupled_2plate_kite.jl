# Copyright (c) 2025 2-Plate Kite Coupled Simulation
# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The kite with two plates and ContinuousAero, as in the example coupled_2plate_kite.jl of SymbolicAWEModels.jl: it flies
# 2 s straight ahead, then the lengths of its steering lines change slowly, to steer it to one side. The circulation of its
# 10 panels is solved after each step. The winch is braked, and there is no gravity.
#
#     bin/run_julia examples/coupled_2plate_kite.jl
#
# A log in the format of KiteUtils.jl is saved to output/2plate_kite.arrow. Read it with `load_log`, or plot it with
# plot_2plate_kite.jl. Its metadata contains a `description` of the test case, and the `lines` between the points.
# The solver is that of the setting solver in data/gui.yml, see select_solver of the menu; the other settings are those of
# the original, in test/data/2plate_kite. It differs from the original in three ways: the points have no
# body_frame_damping, which this package does not support yet; the tolerance is 1e-4 instead of 0.01, with which each solver
# flies another path; and the flight to the steady state is a part of the log. As there, the kite flies a loop that also
# leads below the height of the ground station, because the model has no ground.
# The simulation is in fly_2plate_kite.jl; coupled_2plate_kite_saw.jl runs it with SymbolicAWEModels.jl.

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

start_time = time()  # after activating the project
using SymbolicAWEModels2
include("gui_settings.jl")

set_data_path(joinpath(dirname(@__DIR__), "test", "data", "2plate_kite"))
package, model_options, log_name = SymbolicAWEModels2, (;), "2plate_kite"
solver = gui_setting("solver")
include("fly_2plate_kite.jl")
