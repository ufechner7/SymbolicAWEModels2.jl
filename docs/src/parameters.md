```@meta
CurrentModule = ComposableAWEModels
```

# Parameters

## Project file

`system.yaml` is the project file. It names the other files of a model, relative to its own folder:

```yaml
system:
    sim_settings: "settings.yaml"                             # the settings below
    structural_geometry: "particle_structural_geometry.yaml"  # points, segments, ...
    aero_geometry: "aero_geometry.yaml"                       # sections and polars of a wing
    vsm_settings: "vsm_settings.yaml"                         # settings of the vortex step method
```

Only `sim_settings` is required. The last two are for wings with [`ContinuousAero`](@ref). The file of the structure is not
loaded automatically: give its path to `load_authoring`.

## Settings

`Settings("system.yaml")` reads the settings from the folder given by `set_data_path`. They are those of
[KiteUtils.jl](https://opensourceawe.github.io/KiteUtils.jl/stable/), which has more entries than this package uses. These have
an effect here:

```yaml
system:
    log_file: "data/base"  # required by KiteUtils, but not used
    sample_freq: 20        # 1 / default length of a step                     [Hz]
    g_earth: 9.81          # gravitational acceleration                     [m/s²]

solver:
    solver: "dnordsieckbdf_schur"  # see below
    abs_tol: 1.0e-5        # absolute tolerance                            [m, m/s]
    rel_tol: 1.0e-5        # relative tolerance                                 [-]

kite:                      # for wings with AeroPlate
    alpha_cl: [-180.0, -90.0, 0.0, 20.0, 90.0, 180.0]  # angles of cl_list      [°]
    cl_list:  [0.0, 0.0, 0.2, 1.0, 0.0, 0.0]           # lift coefficients      [-]
    alpha_cd: [-180.0, -90.0, 0.0, 20.0, 90.0, 180.0]  # angles of cd_list      [°]
    cd_list:  [0.5, 1.0, 0.1, 0.2, 1.0, 0.5]           # drag coefficients      [-]

tether:
    cd_tether: 0.958       # drag coefficient of the segments                   [-]
    rho_tether: 724.0      # density of segments without an own one         [kg/m³]

winch:                     # for winches without own values
    drum_radius: 0.1       # radius of the drum                                 [m]
    gear_ratio: 1.0        # speed of the motor divided by that of the drum     [-]
    inertia_total: 0.1     # inertia of motor and drum, at the motor        [kg m²]
    f_coulomb: 5.0         # Coulomb friction, as a force at the tether         [N]
    c_vf: 10.0             # viscous friction, as a force at the tether      [Ns/m]

environment:
    v_wind: 6.0            # wind speed at the height h_ref                   [m/s]
    upwind_dir: -90.0      # where the wind comes from; -90: it blows along x   [°]
    upwind_elevation: 0.0  # angle of the wind above the horizontal plane       [°]
    use_wind_vec: false    # use wind_vec instead of the three values above
    wind_vec: [6.0, 0, 0]  # wind at the height h_ref                         [m/s]
    temp_ref: 15.0         # temperature, which changes the density of the air      [°C]
    height_gnd: 0.0        # height of the ground above sea level               [m]
    rho_0: 1.225           # air density at sea level and 15 °C             [kg/m³]
    profile_law: 3         # see below
    h_ref: 6.0             # reference height                                   [m]
    alpha: 0.08163         # exponent of the power law                          [-]
    z0: 0.0002             # surface roughness                                  [m]
```

A segment without a stiffness, a damping or a diameter in its row gets it from the settings `e_tether`, `rel_damping` and
`d_tether`.

### Solvers

| `solver` | Method |
|---|---|
| `fbdf` | FBDF, a multistep method |
| `rodas5p` | Rodas5P, a Rosenbrock method |
| `dnordsieckbdf` | DNordsieckBDF, a multistep method for implicit problems |

They solve their linear systems with KLU. With `_schur` appended, such as `dnordsieckbdf_schur`, they use a block LU
factorization, [`SchurLU`](@ref), which is much faster. Upper and lower case do not matter.

### Wind profiles

| `profile_law` | Wind speed at the height ``z`` |
|---|---|
| 0 | the same at all heights |
| 1 | power law, ``v \, (z / h_\text{ref})^\alpha`` |
| 2 | logarithmic law, ``v \, \ln(z / z_0) / \ln(h_\text{ref} / z_0)`` |
| 3 | a combination of both |
| 6 | a power law with a low-level jet, fitted to the measured `speeds` [m/s] at the `heights` [m] |

For 6, `v_wind` only has to be larger than 0. A change of the profile needs a new [`init!`](@ref), but the wind itself can be
changed between two steps.
