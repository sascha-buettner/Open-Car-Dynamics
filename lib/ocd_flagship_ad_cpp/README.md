# ocd_flagship_ad_cpp

The flagship vehicle of the simulator (its vehicle model driven without the communication handler) as one
differentiable ODE: a separate, header-only re-implementation of the simulator's equations, templated on the scalar
type (`double`, `Dual1<N>` forward mode, `point_mass::Dual2<N>`), so the exact flagship can be optimised natively
(collocation with the tire loads as algebraic variables, or shooting with forward sensitivities).

Supported is exactly the configuration the flagship runs (`Params::load` rejects every other feature switch):

| subsystem | equations |
|---|---|
| chassis | OCD double track, sprung body heave / roll / pitch, four unsprung masses, corner weights |
| suspension | kinematics tables (jounce x rack: spring, damper, ARB lever, wheel normal, contact point, force / moment jacobians), material velocities, damper curves (bump / rebound), bump stops, travel end stops, front heave element, rear third element, ARBs |
| tires | radial lookup law (stiffness over speed / pressure / load, compliance integral, softening by Fx, manufacturer Fy factor) solved for the loads, MF6.2 forces and moments, low-load continuation, load memory, slip relaxation (incl. front recovery gate), MF6.2 effective rolling radius |
| aero | default model with the attitude map (bounded lift / balance over ride heights) |
| drivetrain | identified engine: crank torque maps, turbo (spools, wastegate PI, plenum deficit, shift cut holds), overrun fuel cut, PT2 gearbox ratio, clutch, LSD (legacy tanh law or stick-slip: setup-sheet capacity, static friction band, stick time constant, capacity build-up / release lag), low-speed inertia, brakes (pressure input, hot friction) |
| steering | damped PT2 actuator with rate and angle limits |

State vector (`sx::N`): the simulator states this configuration integrates (`sx::` indices, `state_names()` gives the
simulator's record names; the stick-slip LSD's capacity lag is the last one, unused by the legacy LSD). Inputs (`Input<T>`): steering request, throttle, four brake pressures (differentiable),
gear / shift request / shift-cut timers (discrete).

## Tire loads

The simulator iterates `rho(Fz; v, p) = soften(Fx(Fz)) * fy_factor(Fy(Fz), rho, Fz) * (rho0 - z_w)` per wheel to
convergence. `Model::evaluate(x, u, Fz)` takes the loads as arguments and returns the law's residuals `res` (a
collocation NLP carries Fz as algebraic variables); `Model::xdot` solves them (Newton in double with the exact
slope, then one Newton step in the scalar type: exact first derivatives of the implicit loads).

## Kinks

`Kinks{smooth=false}` reproduces the simulator's branches (one-sided derivatives at clamps and table knots);
`Kinks{smooth=true, eps}` replaces clamps, max / min / abs, the load-memory and spool-direction switches, the damper
curve sign and the end stops by C-infinity blends. Gears, shift cuts and table knot intervals stay discrete.

## Verification (`test/verify.cpp`)

Snapshots of the simulator (explicit midpoint, hot brakes) over a 5.1 s manoeuvre from
45 m/s (full throttle, 40 / 26 bar braking, 5 -> 4 downshift with shift cut, sinusoidal steering), one row per 10 ms:

| check | result |
|---|---|
| integrate 12 steps from every snapshot, exact kinks | worst state error 3e-9 relative (all states; legacy LSD) |
| one free-running integration over 5.1 s, exact kinks | worst state error 4e-9 relative |
| same, smooth kinks eps 1e-3 | 5e-5 relative on the physical states (wastegate integral on its clamp: 0.2 kPa) |
| Dual1 derivatives of xdot vs central differences (10 directions, off the kinks) | 1e-5 relative |
| cost (one core) | xdot double 92 us, Dual1<10> about 400 us |

```
flagship_ad_verify <params.txt> <snapshots.csv> <steps per row> [smooth eps]   # VERIFY_FREE=1: free run
```

`params.txt` is the simulator's composed parameter set (`name value` lines, arrays as `name.n` / `name.<i>`),
including the string parameters (`# name = value` lines: `drivetrain.LSD_model`,
`drivetrain.LSD_input_torque`) and the identified engine's constants (`drivetrain.engine_maps.boost.dynamics.rpm_reference_rpm`,
`pressure_min_kPa` / `pressure_max_kPa`, `capacity_extrapolation_rpm`, `capacity_extrapolation_throttle_start_pct`
/ `_end_pct`, `drivetrain.engine_maps.torque.fuel_cut.timer_reset_time_s`).

The stick-slip LSD (`drivetrain.LSD_model stick_slip`) was checked against the simulator's LSD functions and its
omega_diff / capacity-lag equations on random drivetrain states (stuck and sliding): identical to rounding.
