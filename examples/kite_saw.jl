# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The simulation of kite.jl with SymbolicAWEModels.jl, to compare the two packages. Run it with sim_kite_saw_clean of the
# menu, or in the project of a checkout of SymbolicAWEModels.jl:
#
#     julia --project=../SymbolicAWEModels.jl examples/kite_saw.jl [kernel|monolith]
#
# The solver is always FBDF, and the backend is by default the kernel. A log in the format of KiteUtils.jl is saved to
# output/kite_saw.arrow.

start_time = time()
using KiteUtils: Logger, SysState, init!, load_log, log!, next_step!, save_log, set_data_path, update_sys_state!
using SymbolicAWEModels
import SymbolicAWEModels: Point

backend_name = get(ARGS, 1, "kernel")
backend = backend_name == "kernel" ? KernelBackend() : backend_name == "monolith" ? MonolithBackend() :
          error("the backend must be monolith or kernel, not $backend_name")
# a new data directory: SymbolicAWEModels.jl stores the compiled model there, and would load it in the next run
data = joinpath(mktempdir(), "kps4")
cp(joinpath(dirname(@__DIR__), "data", "kps4"), data)
set_data_path(data)
println("backend: $backend_name")
package, model_options, log_name = SymbolicAWEModels, (; backend), "kite_saw"
solver = "FBDF"
include("fly_kite.jl")
