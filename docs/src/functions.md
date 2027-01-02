```@meta
CurrentModule = ComposableAWEModels
```

# Functions

## Building a system

```@docs
system_definition
point_type
pulley_type
station_type
set_body_frame_damping
set_world_frame_damping
create_plate_interpolations
```

## Simulation

```@docs
init!
next_step!
run_value
set_run_value!
reposition!
```

## Tethers and winches

```@docs
unstretched_length
set_unstretched_length!
tether_length
winch_force
calc_steady_torque
```

## States and logs

A `SysState` has the state of a system at one time, and a `Logger` stores many of them:

```julia
logger, state = Logger(sam, 101), SysState(sam)
log!(logger, state)
for _ in 1:100
    next_step!(sam)
    update_sys_state!(state, sam)
    log!(logger, state)
end
save_log(logger, "my_run")
```

```@docs
SysState(::SymbolicAWEModel)
Logger(::SymbolicAWEModel, ::Int)
update_sys_state!
update_from_sysstate!
```

## Functions of other packages

The package also exports these functions:

| Function | Documentation |
|---|---|
| `load_authoring` | [KiteGeometry.jl](https://opensourceawe.github.io/KiteGeometry.jl/stable/) |
| `set_data_path`, `get_data_path`, `log!`, `save_log`, `load_log` | [KiteUtils.jl](https://opensourceawe.github.io/KiteUtils.jl/stable/) |
