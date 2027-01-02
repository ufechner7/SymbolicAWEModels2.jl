```@meta
CurrentModule = ComposableAWEModels
```

# Coordinate frames

There are two frames:

- **World frame** (`w`, ENU): the frame of the simulation, with x to the east, y to the north and z up. Positions, velocities,
  forces and the wind are in this frame, unless their name says something else.
- **Body frame** (`b`, KA): the frame of a wing. `R_b_to_w` turns a vector from this frame to the world frame.

## Transforms

A system can be defined in any position that is convenient, in the column `pos_cad` of a YAML file or `pos_ENU` in Julia. A
transform then moves its points to where the run starts, `pos_ENU`:

1. **Translation:** its base point moves to `base_pos`.
2. **Rotation:** the points turn about the base point, until the point `rot_point`, or the wing `wing_idx`, has the given
   `elevation` and `azimuth`. The azimuth is zero in the east and positive towards the north.
3. **Heading:** a system with a wing turns about the line from the base to the wing, until the wing has the given `heading`.

In a YAML file, with angles in degrees:

```yaml
transforms:
  data:
    - name: tf
      elevation: 70.0
      azimuth: 0.0
      heading: 0.0
      base_pos: [0, 0, 0]
      base_point_idx: ground
      wing_idx: main_wing         # or rot_point_idx with a point
```

Instead of `base_pos`, a transform can have a `base_transform_idx`: its base is then the point that the other transform turned.

`load_authoring` places the points, and also returns the transforms. In Julia, call `KiteGeometry.place!(definition,
transforms)`, see the [tutorial](tutorial_julia.md#Step-1:-a-simple-tether). Give the transforms also to
[`SymbolicAWEModel`](@ref): their rates, such as `elevation_vel`, give the points their velocity at the start, and the base
point is the origin of the `elevation` and the `azimuth` of the wing. Without a transform, the points start where they were
defined.

### Turning a running kite

`sam.transforms` are the transforms of a run. Change their angles, then call [`reposition!`](@ref), to turn the kite with its
tether to another place in the sky:

```julia
sam.transforms[1].elevation = deg2rad(60)
sam.transforms[1].heading = deg2rad(20)
reposition!(sam)
```

The velocities turn with the points, and the lengths and tensions stay the same. The simulation goes on from there with the next
`next_step!`, without an `init!`. The example
[`reposition.jl`](https://github.com/ufechner7/ComposableAWEModels.jl/blob/main/examples/reposition.jl) does this several times.

## Body frame of a wing

The frame of a wing follows from the present positions of its reference points, so it moves with the wing and follows its
deformation:

```yaml
wings:
  data:
    - name: main_wing
      dynamics_type: PARTICLE_DYNAMICS
      stations: [left, center, right]
      origin_idx: kcu
      z_ref_points: [kcu, le_center]
      y_ref_points: [le_right, le_left]
```

From the positions ``\mathbf{p}`` of these points:

1. ``\mathbf{z} = \text{normalize}(\mathbf{p}_{z2} - \mathbf{p}_{z1})``
2. ``\mathbf{y}_\text{temp} = \text{normalize}(\mathbf{p}_{y2} - \mathbf{p}_{y1})``, about the direction of the span
3. ``\mathbf{x} = \text{normalize}(\mathbf{y}_\text{temp} \times \mathbf{z})``, along the chord
4. ``\mathbf{y} = \mathbf{z} \times \mathbf{x}``
5. ``R_{b \to w} = [\mathbf{x} \;\; \mathbf{y} \;\; \mathbf{z}]``, and the origin is the position of `origin_idx`

Each reference can also be a list of points, whose mean position then counts, or a list of points with weights.

The pose and the motion of a wing are run values:

```julia
run_value(sam, :wings, :main_wing, :pos_w)     # origin in the world frame [m]
run_value(sam, :wings, :main_wing, :R_b_to_w)  # rotation matrix
run_value(sam, :wings, :main_wing, :Q_b_to_w)  # the same as a quaternion
run_value(sam, :wings, :main_wing, :va_b)      # apparent wind in the body frame [m/s]
```

All of them are listed at [`run_value`](@ref).
