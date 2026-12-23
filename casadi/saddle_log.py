# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only
"""Write a log of the saddle form as src/log.jl does: an Arrow file that `load_log` of
KiteUtils.jl reads. Columns that it can do without are left out; `load_log` sets them to zero."""

import numpy as np
import pyarrow as pa


def vectors(values):
    """(rows, numbers) as a column of vectors of fixed length."""
    values = np.asarray(values, np.float32)
    return pa.FixedSizeListArray.from_arrays(pa.array(values.ravel()), values.shape[1])


def save_log(file, times, positions, velocities, *, name, solver, springs, fixed):
    """Save the `positions` [m] and `velocities` [m/s] of all nodes, (times, nodes, 3), at the
    `times` [s] to `file`. `springs` are pairs of nodes, counted from 0, `fixed` a bool per node."""
    rows = len(times)
    columns = {"time": pa.array(np.asarray(times, float))}
    for k, axis in enumerate("XYZ"):
        columns[axis] = vectors(positions[:, :, k])
        columns["V" + axis] = vectors(velocities[:, :, k])
    zeros = pa.array(np.zeros(rows, np.float32))
    columns["sys_state"] = pa.array(np.zeros(rows, np.int16))
    columns["vel_kite"] = vectors(np.zeros((rows, 3)))
    columns.update({key: pa.array(np.zeros(rows)) for key in ("t_sim", "e_mech")})
    columns.update({key: zeros for key in ("depower", "steering", "v_app")})
    # load_log needs at least one tether and one winch
    columns.update({key: vectors(np.zeros((rows, 1)))
                    for key in ("l_tether", "v_reelout", "winch_force")})
    free = [f"var_{i:02}" for i in range(1, 17)]
    fields = [pa.field(key, value.type, nullable=False) for key, value in columns.items()]
    fields += [pa.field(key, zeros.type, nullable=False, metadata={"name": key}) for key in free]
    metadata = {"name": name, "solver": solver, "frame_convention": "KA",
                "springs": ";".join(f"{a + 1} {b + 1}" for a, b in springs),
                "fixed": " ".join(str(i + 1) for i in np.flatnonzero(fixed))}
    schema = pa.schema(fields, metadata=metadata)
    table = pa.Table.from_arrays([*columns.values(), *[zeros] * len(free)], schema=schema)
    file.parent.mkdir(exist_ok=True)
    options = pa.ipc.IpcWriteOptions(compression="lz4")
    with pa.ipc.new_file(str(file), schema, options=options) as writer:
        writer.write_table(table)
