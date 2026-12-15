# MIMO Vector Sensor Capacity Analysis

## Overview

This research project investigates the channel capacity and statistical characteristics of Multiple-Input Multiple-Output (MIMO) wireless communication systems employing electromagnetic vector sensors at the transmitter and receiver.

The objective is to analyze how polarization diversity and spatial diversity influence channel capacity, capacity distribution, and capacity variance across different Signal-to-Noise Ratio (SNR) levels.

The system is implemented in MATLAB using a three-dimensional ray-based multipath channel model and Monte Carlo simulations.

## System Configurations

Four MIMO configurations are considered:

| Configuration | Transmitter | Receiver |
|---------------|-------------|----------|
| NN | Normal Sensor | Normal Sensor |
| VN | Vector Sensor | Normal Sensor |
| NV | Normal Sensor | Vector Sensor |
| VV | Vector Sensor | Vector Sensor |

A normal sensor consists of a single electric dipole, while a vector sensor consists of three co-located orthogonal electric dipoles oriented along the x, y, and z axes.

## System Model

The current simulation considers:

- 2 transmitter sensor locations
- 2 receiver sensor locations
- Half-wavelength antenna spacing
- 5 multipath propagation rays
- Fixed azimuth and elevation angles
- Equal AoA and AoD direction parameters for each ray
- Complex Gaussian channel coefficients
- Additive White Gaussian Noise (AWGN)
- Equal total transmit power across configurations
- Uniform power allocation across transmit ports
- 5,000 Monte Carlo realizations
- SNR range from -10 dB to 25 dB

## Mathematical Framework

The channel model incorporates:

- Three-dimensional propagation direction vectors
- Polarization projection matrices
- Transmit and receive array steering vectors
- Kronecker product-based channel construction
- Complex Gaussian multipath fading
- Channel covariance analysis
- Eigenvalue-based MIMO capacity calculation
- Low-SNR and high-SNR capacity variance analysis

## Simulation and Analysis

The MATLAB simulations evaluate:

1. Average channel capacity versus SNR
2. Capacity scatter plots across SNR levels
3. Probability density functions of channel capacity
4. Gaussian approximation of capacity distributions
5. Capacity variance versus SNR
6. Analytical characterization of capacity variance
7. Comparison of the four sensor configurations

## MATLAB Scripts

### vector_mimo_fixed_angles_scatter.m

Implements the three-dimensional ray-based MIMO channel model and performs Monte Carlo simulations to evaluate capacity, capacity distributions, and variance for the NN, VN, NV, and VV configurations.

### capacity_vs_snr.m

Evaluates the analytical capacity variance expression for a ray-based MIMO channel and investigates its dependence on SNR.

## Key Observations

- The Vector-Vector configuration achieves the highest average capacity in the current simulation.
- Receive-side vector sensors improve capacity through additional polarization observations.
- Transmit-side vector sensors do not necessarily guarantee capacity improvement under equal total transmit power.
- Absolute capacity variance increases with SNR over the simulated range.
- The Vector-Vector configuration exhibits the largest absolute capacity variance.
- The analytical ray-based variance expression increases with SNR and approaches a finite asymptotic limit under its underlying assumptions.

These observations are specific to the current channel model and simulation assumptions.

## Requirements

- MATLAB

## How to Run

1. Clone or download the repository.
2. Open the repository folder in MATLAB.
3. Run the MATLAB simulation scripts.
4. Analyze the generated capacity and variance plots.

## Future Work

- Incorporating angular spread
- Modeling spatial and polarization correlation
- Extending the model to arbitrary M × N configurations
- Investigating non-white and correlated noise
- Analyzing outage capacity and communication reliability
- Developing configuration-specific analytical capacity variance expressions
- Extending the framework toward 6G wireless communication systems

## Reference

H. Ge, K. D. Wong, M. Barton, and J. C. Liberti,
"Statistical Characterization of Multiple-Input
Multiple-Output (MIMO) Channel Capacity," 2002.

## Research Information

**Author:** Hemanth Reddy Katikala

**Research Advisor:** Prof. Hongya Ge

**University:** New Jersey Institute of Technology (NJIT)

**Department:** Electrical and Computer Engineering

**Program:** M.S. in Telecommunications

## Project Status

Ongoing graduate research in wireless communications,
MIMO systems, electromagnetic vector sensors, and
statistical signal processing.
