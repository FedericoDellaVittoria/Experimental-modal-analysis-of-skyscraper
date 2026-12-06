# Experimental Modal Analysis & Parameter Identification of Citywave’s structure in Milan

MATLAB implementation for modal parameter identification, mode shape reconstruction, and numerical/experimental validation developed for Citywave’s building in Milan.

## Project Overview

This repository is divided as follows:

- Part A — Cantilever Beam Modal Analysis & Curve Fitting:
  - Analytical computation of natural frequencies and normalized mode shapes for an aluminum rectangular cantilever beam.
  - Reconstruction of Frequency Response Functions (FRFs) using Rayleigh proportional damping across multiple sensor locations.
  - Multi-mode FRF curve fitting via nonlinear least-squares optimization, initialized with peak picking and the phase derivative method, followed by mode shape reconstruction.

- Part B — Canopy Structure (CityWave) Experimental Modal Analysis:
  - Processing of 202 experimental FRFs acquired in a wind-tunnel test on a scaled canopy model excited via swept sine (modal shaker) and measured with a scanning laser Doppler vibrometer.
  - Identification of natural frequencies from the averaged FRF magnitude spectrum and frequency scaling to full-scale structural values.
  - Damping ratio estimation via the half-power bandwidth (peak picking) method using an 80% peak-amplitude threshold to select anti-nodal sensors.
  - Spatial interpolation of experimental mode shapes onto the Finite Element Model (FEM) mesh and quantitative correlation using MAC and CoMAC.

## Repository Structure

- partA/ — MATLAB scripts and functions for the analytical model, FRF synthesis, `lsqnonlin` curve fitting, and cantilever beam mode shape reconstruction.
- partB/ — MATLAB scripts and functions for canopy FRF processing, damping estimation, FEM mesh interpolation, and MAC/CoMAC evaluation.
- data/ — input .mat datasets (e.g., FRF_H1, punti_laser, Connectivity, modal_output).
- docs/Report.pdf — full project report.

## Authors

Federico Della Vittoria and 3 students of Politecnico di Milano.