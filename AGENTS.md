# Instructions for coding agents

This repository is public. The parameters of the vehicles it is used with are confidential: they live only in
private parameter files outside this repository and are loaded at runtime.

## No vehicle values in the repository

- Never commit real or realistic vehicle values: masses, inertias, geometry, suspension and kinematics, springs,
  dampers, tire coefficients and curves, aerodynamics, engine maps, gearbox, brakes, actuators, controller gains,
  simulator step sizes or any other number taken or derived from a private parameter file. Rounded, scaled or
  perturbed copies count as copies.
- This holds everywhere: parameter defaults, fallbacks, tests, examples, documentation, code comments and commit
  messages.
- Parameter defaults are blank placeholders: 1.0 for factors and coefficients, 0 where 0 switches a feature off,
  or unset (NaN) with a loader that throws when the key is missing. A placeholder must never add up to a plausible
  vehicle.
- Models get their values only by loading the private parameter files. Do not add a vehicle parameter file to the
  repository.
- Constants that a private implementation hard-codes are vehicle values as well: make them parameters.
- Do not name the vehicles, private repositories or tools the values come from; write "the simulator" or "a
  private parameter file".
- Tests use the public defaults already on `main` (for example the MF52 tire in
  `lib/ocd_tire_models_cpp/src/mf_52.cpp`) or clearly arbitrary values.
- Before committing, check the diff for numeric literals in defaults, fallbacks, tests and comments.

## Licensing and third-party code

- New files carry the one-line header `// Copyright <year> TUM Autonomous Motorsport`; new packages declare
  `<license>Apache 2.0</license>` in `package.xml`. No other copyright holders or license notices.
- Do not copy third-party code. Implement models from the published equations and cite the publications in
  comments; do not reference other implementations.
