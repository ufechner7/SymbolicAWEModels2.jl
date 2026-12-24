# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The changing wind of saddle_form.jl, saddle_form_api.jl, saddle_form_saw.jl and saddle_errors.jl. The
# function gust_wind of casadi/saddle_form.py is the same: change both.

"""The wind [m/s] at the time `t` [s], x, y and z: `v_wind` in x with smooth gusts, always the same ones,
so that different packages can be compared. It is the same at all heights."""
gust_wind(v_wind, t) =
    [v_wind * (1 + 0.3 * sin(2π * t) + 0.1 * sin(2π * 3.7 * t)), 0.2 * v_wind * sin(2π * 0.7 * t), 0.0]
