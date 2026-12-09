# Ultrasonic Multistatic Imaging with Undersampling

MATLAB research code accompanying the publication:

**Ultrasonic Probing System with Multiple Transmitters and Multiple Receivers with Undersampling**

[Read the publication – PIER](https://www.jpier.org/issues/reader.html?pid=22082905)

## Repository contents

This repository contains the original MATLAB script and a first refactoring
of its planar array geometry and point-target simulation.

### Implemented modules

- `src/geometry/generate_array_geometry.m` — generates 37 transmitter
  positions, 61 receiver positions, and the original selection of 32 active
  transmitters.
- `src/simulation/simulate_point_target.m` — implements the point-scatterer
  simulation and spatial matched-filtering sequence from `S_N_R1.m`.
- `src/simulation/calculate_array_response.m` — implements the diagnostic
  frequency-dependent array-response calculations.
- `src/simulation/plot_point_target_result.m` — plots geometry, target mask,
  and simulated image.
- `examples/example_point_target_simulation.m` — runnable example.
- `legacy/S_N_R1.m` — unchanged copy of the supplied original script.

## Run the point-target example

Open MATLAB at the repository root and run:

```matlab
run('examples/example_point_target_simulation.m')
```

The example uses 32 active transmitters and all 61 receiver positions,
including the central receiver.

## Main simulation parameters

| Parameter | Value |
|---|---:|
| Transmitters used | 32 |
| Receiver positions | 61 |
| Frequency range | 38–43 kHz |
| Frequency points | 16 |
| Imaging grid | 256 × 256 |
| Grid extent | 0.78 m × 0.78 m |
| Sound velocity | 340 m/s |
| Imaging-plane height | 0.3 m |
| Point-target mask radius | 0.01 m |

## Important reproducibility note

The refactoring preserves the equations and processing order visible in the
original point-target section, while adding explicit dimensions and bounds
checks for spatial grid placement. Numerical equivalence has not yet been
certified. Compare intermediate arrays and reconstructed images against the
legacy script in MATLAB before treating this refactoring as a validated
reproduction of the published results.

## Experimental data

The experimental measurement file is not included. Do not redistribute
original measurements without confirming the relevant permissions. See
`data/README.md`.

## Research publication

**Ultrasonic Probing System with Multiple Transmitters and Multiple Receivers
with Undersampling**, *Progress In Electromagnetics Research*.

[Publication page](https://www.jpier.org/issues/reader.html?pid=22082905)
