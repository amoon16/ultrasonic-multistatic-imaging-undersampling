# Point-target simulation methodology

This document describes the processing sequence implemented in
`src/simulation/simulate_point_target.m`, based on the uploaded
`S_N_R1.m` source.

## Configuration

- Active transmitters: 32, selected from the 37 generated positions using
  `indx = [1:11,14:18,20:24,27:37]`.
- Receivers: all 61 generated receiver positions, including the central one.
- Frequency range: 38–43 kHz.
- Frequency samples: 16, generated using the original expression
  `F = f1 + (f2-f1)/Nf*(0:Nf-1)`.
- Imaging grid: 256 x 256 points over 0.78 m x 0.78 m.
- Sound velocity: 340 m/s.
- Transmitter-to-image-plane height: 0.3 m.
- Point-target mask: circular region with radius 0.01 m around the origin.

## Processing sequence

1. Generate the frequency-dependent spatial reference field `Gnf`.
2. Calculate its shifted 2D Fourier transform `FGnf`.
3. Construct the receiver spatial distribution `RD` by placing the original
   Gaussian element weights on the image grid.
4. Construct the point-scatterer mask `M`.
5. Calculate the distance from each active transmitter to each image-grid point.
6. Generate `Unf` using the point mask, propagation phase, and reference field.
7. Apply receiver spatial weighting to obtain `U1nf`.
8. Apply the conjugated reference spectrum to obtain `U2nf`.
9. Apply transmitter-dependent phase compensation to obtain `U3nf`.
10. Sum over transmitters to obtain `U4nf`, then sum over frequency points.
11. Calculate the signal and background components and their ratio.

## Preservation and implementation notes

The original file is retained as `legacy/S_N_R1.m`. The refactored code uses
explicit array dimensions and bounds checks when placing element weights on
the finite image grid. The formulas and processing order are based on the
uploaded source, but numerical equivalence should be established by running
both implementations in MATLAB and comparing intermediate arrays and final
images.

The original script's `U3nf` assignment replaces the value for each frequency
rather than accumulating over frequency inside that loop. The refactored
function preserves that behavior.

The script also contains separate diagnostic calculations (`SD`, `PTnf`,
and `PRnf`). These are implemented in `calculate_array_response.m`.
