# Ultrasonic Multistatic Imaging with Undersampling

MATLAB research implementation accompanying the publication:

**Ultrasonic Probing System with Multiple Transmitters and Multiple Receivers with Undersampling**

[Read the published paper – PIER](https://www.jpier.org/issues/reader.html?pid=22082905)

## 1. Overview

This project provides MATLAB code for an experimental ultrasonic probing and imaging system operating in air. The system employs multiple transmitters and multiple receivers positioned in the same plane.

The research investigates wideband ultrasonic probing in the frequency range of 38–43 kHz, with parallel acquisition of receiver signals using undersampling at 18 kHz.

The proposed system uses an optimized planar transmitter–receiver arrangement to reduce imaging artifacts and noise. Image formation is based on spatially matched filtering of the measured signals.

## 2. Main research features

- Coplanar multistatic transmitter–receiver array configuration.
- Wideband ultrasonic probing in air (38–43 kHz).
- Undersampled parallel acquisition of receiver signals.
- Forward modeling of transmitter–receiver propagation paths.
- Processing of experimentally acquired ultrasonic measurements.
- Spatially matched filtering and acoustic image reconstruction.
- Experimental investigation of scattering objects, including objects hidden behind sound-permeable barriers.

## 3. MATLAB implementation

The repository is organized into modules covering:

1. Array geometry generation.
2. Acoustic forward modeling.
3. Experimental data preparation.
4. Signal processing and spatially matched filtering.
5. Image reconstruction and visualization.

## 4. Experimental configuration

The supplied experimental processing scripts use:

- 37 physical transmitter positions, with 32 active channels in the supplied measurement dataset.
- 60 selected receiver positions.
- Ultrasonic probing frequencies from 38 kHz to 43 kHz.
- Receiver sampling frequency of approximately 18.088 kHz in the supplied MATLAB processing script.

The exact experimental parameters and channel mappings are documented in the corresponding configuration files.

## 5. Research publication

**Ultrasonic Probing System with Multiple Transmitters and Multiple Receivers with Undersampling**

Published in *Progress In Electromagnetics Research*.

[Publication page](https://www.jpier.org/issues/reader.html?pid=22082905)

This repository is intended to support research reproducibility and further development of planar multistatic ultrasonic imaging systems.

## 6. Data availability

Experimental measurement files are not included by default. Their availability will depend on permission to redistribute the original research data. Synthetic examples and instructions for processing locally stored measurements will be provided where possible.

## 7. Software

- MATLAB
- Signal processing and numerical computation

## 8. License and citation

Please consult the repository license and publication citation before using or redistributing this implementation.
