# Copyright (c) 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only
"""The simulation of examples/saddle_form.jl with CasADi from Python, to compare the two.

    uv run --project casadi casadi/saddle_form.py [clean]

One spring is written once as a CasADi kernel. The package symawe_casadi compiles it with its
Jacobian to C, assembles the sparse Jacobian and integrates with its own Rodas5P and block LU.
It needs a C compiler. The compiled kernel is kept in ~/.cache/symawe_casadi. With `clean` it is
compiled again, to a temporary folder, to show the full build time.

The model is that of examples/saddle_model.jl: the same files, spring law, air drag and
mass of the springs, first step and stops at the samples. The settings grid, prestretch,
dyneema, tolerance and runs are those of data/gui.yml, but not solver: it is always Rodas5P.
The setting casadi_tolerance, unless it is `same`, replaces tolerance: at the same tolerance, the
error of Rodas5P is smaller than that of FBDF. With a v_wind that is not 0, a gusty wind blows, which
changes every wind_interval seconds.
A log in the format of KiteUtils.jl is saved to output/saddle_form_casadi.arrow, for
examples/plot_saddle.jl. The times of the runs include collecting the states at each sample, but not
writing the file.
"""

import time

START_TIME = time.perf_counter()

import os
import shutil
import sys
import tempfile
from pathlib import Path

import casadi as ca
import numpy as np
import scipy.sparse as sp
import yaml

from saddle_log import save_log
from symawe_casadi.kernels import kernel
from symawe_casadi.network import Network
from symawe_casadi.simulate import Simulator

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data" / "saddle_form"
PRESTRETCH = 0.98  # rest length over start length, as in examples/saddle_model.jl


@kernel(dict(pos_a=3, pos_b=3, vel_a=3, vel_b=3, wind=3),
        dict(stiffness=1, damping=1, rest=1, diameter=1, cd=1, rho0=1, height_gnd=1))
def saddle_spring(pos_a, pos_b, vel_a, vel_b, wind, stiffness, damping, rest, diameter, cd, rho0,
                  height_gnd):
    """The forces [N] of a spring on its two ends, as `spring_forces` in src/kernel.jl."""
    delta = pos_b - pos_a
    length = ca.norm_2(delta)
    unit = delta / length
    pull = (stiffness * (length - rest) + damping * ca.dot(vel_b - vel_a, unit)) * unit
    # the air drag in a wind that is the same at all heights, half on each end
    height = ca.fmax((pos_a[2] + pos_b[2]) / 2, 0)
    rho = rho0 * ca.exp(-(height + height_gnd) / 8550)
    apparent = wind - (vel_a + vel_b) / 2
    normal = apparent - ca.dot(apparent, unit) * unit
    speed = ca.sqrt(ca.dot(apparent, apparent) + 1e-24)  # smooth at zero speed
    half_drag = 0.25 * rho * cd * speed * length * diameter * normal
    return dict(force_a=pull + half_drag, force_b=-pull + half_drag)


def gust_wind(v_wind, t):
    """The wind [m/s] at the time `t` [s], as `gust_wind` in examples/wind.jl: change both."""
    return np.array([v_wind * (1 + 0.3 * np.sin(2 * np.pi * t) + 0.1 * np.sin(2 * np.pi * 3.7 * t)),
                     0.2 * v_wind * np.sin(2 * np.pi * 0.7 * t), 0.0])


def read_gui():
    """The settings of sim_saddle; the default ones for those that data/gui.yml lacks."""
    default, own = ROOT / "data" / "gui.yml.default", ROOT / "data" / "gui.yml"
    if not own.exists():
        shutil.copyfile(default, own)
    return {**yaml.safe_load(default.read_text())["gui"], **yaml.safe_load(own.read_text())["gui"]}


class Saddle:
    """The net of a mesh file: `start` (nodes, 3) [m], `fixed` (nodes,), the `springs`
    (springs, 2) as pairs of nodes, and the parameters of the springs, nodes and simulation."""

    def __init__(self, file, prestretch, dyneema, tolerance, v_wind=0.0, wind_interval=0.02):
        settings = yaml.safe_load((DATA / "settings.yaml").read_text())
        data = yaml.load(file.read_text(), getattr(yaml, "CSafeLoader", yaml.SafeLoader))
        if dyneema:
            data["params"].update(yaml.safe_load((DATA / "dyneema.yaml").read_text()))
        params, nodes, environment = data["params"], data["nodes"], settings["environment"]
        if params["compression_frac"] != 1 or params["v_wind"] != 0:
            raise ValueError(f"{file}: compression_frac must be 1 and v_wind 0")
        self.start = np.array([[node[axis] for axis in "xyz"] for node in nodes], float)
        self.fixed = np.array([node.get("fixed", False) for node in nodes])
        self.springs = np.array([[c["i"], c["j"]] for c in data["connections"]])
        self.springs -= int(data.get("one_based", True))
        a, b = self.springs.T
        lengths = np.linalg.norm(self.start[b] - self.start[a], axis=1)
        self.rest = PRESTRETCH * lengths if prestretch else np.full(len(a), params["rest_length"])
        self.constants = dict(
            stiffness=params["unit_stiffness"] / self.rest,
            damping=params["unit_damping"] / self.rest, rest=self.rest,
            diameter=params["diameter"], cd=settings["tether"]["cd_tether"],
            # as AtmosphericModels.jl: rho_0 at temp_ref, scaled to 15 °C
            rho0=(15 + 273.15) / (environment["temp_ref"] + 273.15) * environment["rho_0"],
            height_gnd=environment.get("height_gnd", 0.0))
        # Each node carries half the mass of its springs. Not with np.add.at: that of NumPy 2.5.5
        # reads beyond the end of values that it has to broadcast
        per_length = settings["tether"]["rho_tether"] * np.pi * (params["diameter"] / 2) ** 2
        self.masses = np.array([node.get("mass", params["mass"]) for node in nodes], float)
        for ends in (a, b):
            self.masses += np.bincount(ends, per_length * self.rest / 2, len(nodes))
        self.damping = params["world_frame_damping"] * self.masses  # [Ns/m]
        self.gravity = params["g_earth"]
        self.n_steps = params["n_steps"]
        self.dt = 1 / settings["system"]["sample_freq"]
        self.abstol = self.reltol = tolerance
        if wind_interval <= 0:
            raise ValueError("wind_interval must be positive")
        self.v_wind, self.wind_interval = v_wind, wind_interval

    @property
    def free(self):
        """The numbers of the free nodes, in the order of their states."""
        return np.flatnonzero(~self.fixed)

    def network(self):
        """The model as a network of `symawe_casadi`: its fields and what fills them in."""
        n, free = len(self.start), self.free
        n_free, n_springs = len(free), len(self.springs)
        a, b = self.springs.T
        net = Network()
        for name in ("x.pos", "x.vel"):
            net.add_field(name, 3, n_free, rows=False)
        net.add_field("p.wind", 3, 1, rows=False)  # a parameter: simulate can change it
        for name in ("d.pos", "d.vel"):
            net.add_field(name, 3, n_free, rows=False)
        net.add_field("pos", 3, n, np.where(self.fixed, self.start.T, 0.0))
        net.add_field("vel", 3, n)
        net.add_field("force", 3, n, np.outer([0, 0, -self.gravity], self.masses))
        net.copy("pos", free, "x.pos")
        net.copy("vel", free, "x.vel")
        net.copy("d.pos", np.arange(n_free), "x.vel")
        net.copy("force", free, "x.vel", -self.damping[free])
        net.apply(saddle_spring, n_springs,
                  dict(pos_a=("pos", a), pos_b=("pos", b), vel_a=("vel", a), vel_b=("vel", b),
                       wind=("p.wind", 0)),
                  self.constants,
                  dict(force_a=[("force", a, 1.0)], force_b=[("force", b, 1.0)]))
        accelerate = sp.coo_matrix((1 / self.masses[free], (free, np.arange(n_free))),
                                   shape=(n, n_free))
        net.combine("d.vel", "force", accelerate)
        return net

    def simulator(self):
        return Simulator(self.network(), self.dt, self.abstol, self.reltol)

    def simulate(self, simulator):
        """The states at the start and at each sample, (samples + 1, states)."""
        x = np.concatenate([self.start[self.free].ravel(), np.zeros(3 * len(self.free))])
        simulator.start(x)
        simulator.compiled.step_size = self.dt  # the first step, as in saddle_form.jl
        if self.v_wind == 0:
            return np.vstack([x, simulator.advance(np.zeros((self.n_steps, 3)), None)])
        states, time = [x], 0.0
        for stop, is_sample in self.stops():
            simulator.dt = stop - time
            # the wind since the last change
            changed = np.floor(time / self.wind_interval + 1e-6) * self.wind_interval
            state = simulator.step(gust_wind(self.v_wind, changed))
            if is_sample:
                states.append(state)
            time = stop
        return np.array(states)

    def stops(self):
        """The times [s] at which the simulation stops after the start, the samples and the changes
        of the wind, and for each if it is a sample."""
        samples = self.dt * np.arange(1, self.n_steps + 1)
        changes = self.wind_interval * np.arange(1, int(samples[-1] / self.wind_interval) + 1)
        # rounded, so that a change at a sample is not a time just next to it
        times = np.unique(np.round(np.r_[samples, changes], 9))
        return list(zip(times, np.isin(times, np.round(samples, 9))))

    def nodes(self, states):
        """The positions [m] and velocities [m/s] of all nodes, (samples + 1, nodes, 3)."""
        positions = np.repeat(self.start[None], len(states), axis=0)
        velocities = np.zeros_like(positions)
        half = states.shape[1] // 2
        positions[:, self.free] = states[:, :half].reshape(len(states), -1, 3)
        velocities[:, self.free] = states[:, half:].reshape(len(states), -1, 3)
        return positions, velocities


def report(name, prestretch, saddle, states, evaluations):
    """Print the results in the format of `report_saddle` in examples/saddle_form.jl."""
    free, final = saddle.free, saddle.nodes(states[-1:])[0][0]
    moved = np.linalg.norm(final[free] - saddle.start[free], axis=1)
    probe = free[0]
    print(f"CasADi {ca.__version__}, {name}: {len(saddle.start)} nodes, {len(free)} free "
          f"({6 * len(free)} states), {len(saddle.springs)} springs")
    print(f"rest lengths ({'prestretch' if prestretch else 'rest_length'}): "
          f"{saddle.rest.min():.4g} to {saddle.rest.max():.4g} m")
    print(f"rodas5p: {evaluations['steps']} steps, {evaluations['rejected']} rejected")
    print(f"node {probe + 1} at t = {saddle.n_steps * saddle.dt:g} s: "
          f"{np.round(final[probe], 9).tolist()} m")
    print(f"displacement: max {moved.max():.4f} m, mean {moved.mean():.4f} m")


def main():
    gui = read_gui()
    gui["prestretch"] = gui["prestretch"] or gui["dyneema"]  # as in examples/saddle_model.jl
    own = gui["casadi_tolerance"]
    tolerance = float(gui["tolerance"] if own == "same" else own)  # YAML reads 1e-5 as a string
    name, runs = f"saddle_gridsize{gui['grid']}.yaml", gui["runs"]
    start = time.perf_counter()
    saddle = Saddle(DATA / name, gui["prestretch"], gui["dyneema"], tolerance,
                    float(gui["v_wind"]), float(gui["wind_interval"]))
    simulator = saddle.simulator()
    build_time = time.perf_counter() - start

    times = []
    for _ in range(runs):
        start = time.perf_counter()
        states = saddle.simulate(simulator)
        positions, velocities = saddle.nodes(states)
        times.append(time.perf_counter() - start)
    report(name, gui["prestretch"], saddle, states, simulator.evaluations)
    wind = f", wind {saddle.v_wind} m/s, changing every {saddle.wind_interval} s" if saddle.v_wind else ""
    print(f"tolerance: {tolerance}{', dyneema' if gui['dyneema'] else ''}{wind}")
    print(f"build {build_time:.2f} s, first run {1e3 * times[0]:.2f} ms", end="")
    if runs > 1:
        print(f", best of {runs} runs {1e3 * min(times):.2f} ms, "
              f"{1e6 * min(times) / simulator.evaluations['steps']:.1f} µs per step", end="")
    print(f"\ntotal {time.perf_counter() - START_TIME:.2f} s")
    file = ROOT / "output" / "saddle_form_casadi.arrow"
    save_log(file, saddle.dt * np.arange(len(states)), positions, velocities,
             name=f"CasADi, {name}", solver="rodas5p", springs=saddle.springs, fixed=saddle.fixed)
    print(f"Saved the log {file.relative_to(ROOT)}.")


if __name__ == "__main__":
    if sys.argv[1:] == ["clean"]:
        with tempfile.TemporaryDirectory() as directory:
            os.environ["XDG_CACHE_HOME"] = directory  # where symawe_casadi keeps its kernels
            main()
    elif sys.argv[1:]:
        sys.exit(f"unknown arguments {sys.argv[1:]}: the only one is clean")
    else:
        main()
