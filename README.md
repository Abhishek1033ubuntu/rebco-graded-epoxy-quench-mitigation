# REBCO Graded Epoxy and Quench Mitigation Study

[![AI Collaboration: Google Gemini](https://img.shields.io/badge/AI%20Collaboration-Google%20Gemini-blue)](#)
[![Support via PayPal](https://img.shields.io/badge/Support-PayPal-00457C?logo=paypal)](https://www.paypal.me/Abhishek1033ubuntu)

## Overview

This repository provides a two-part simulation workflow for evaluating a two-layer mesh-infiltrated cryogenic resin formulation and coupled quench mitigation strategy in high-field Rare-Earth Barium Copper Oxide (REBCO) superconducting coil windings:

1. **Two-Layer Mesh-Graded Epoxy Optimization (`src/optimize_graded_epoxy.py`):** Evaluates hybrid formulations combining a toughened resin matrix with hexagonal boron nitride (h-BN), aluminum nitride (AlN), and negative-CTE zirconium tungstate (ZrW2O8) across cryogenic thermal contraction alignment (300 K to 4.2 K), effective thermal conductivity (k_eff), relative permittivity (epsilon_r), and impregnation viscosity.
2. **Transient Hotspot and Surge Impedance Verification (`src/simulate_quench_mitigation.py`):** Models localized disturbance heat spikes (6.5 MJ/m3), radial turn-to-turn current bypass, and fast Coupling-Loss Induced Quench (CLIQ) current decay alongside distributed turn-to-turn capacitance and characteristic surge impedance (Z0).

## Author & Credentials

- **Author:** Abhishek Singh
- **ORCID:** https://orcid.org/0009-0004-6913-096X
- **GitHub:** https://github.com/Abhishek1033ubuntu
- **Affiliation:** Independent Researcher

## Key Simulation Findings (Colab Benchmarks)

- **Graded vs. Uniform Trade-Off:** A two-layer stack with a controlled inner buffer and outer-to-inner mesh infiltration improves quench stability margin over a uniform baseline while keeping relative permittivity near ~4.0-4.15.
- **High-Current Quench Mitigation (800 A, 20 K Bath):** Passive graded epoxy alone reduces peak runaway temperature compared to an unfilled baseline, but at 800 A with 35% radial bypass alone, the hotspot still stalls in a normal state (~178 K). Adding fast CLIQ energy extraction (1.0 ms trigger, 6.0 ms decay constant) arrests the peak (~135.6 K) and restores cryogenic recovery (~20 K).
- **Model Scope:** Parameter weights and lumped electro-thermal/mechanical coefficients are exploratory simulation models intended for iterative numerical study and experimental calibration.

## Usage

Run either script in Google Colab or a local Python environment with `numpy`, `pandas`, and `matplotlib` installed:

```bash
python src/optimize_graded_epoxy.py
python src/simulate_quench_mitigation.py
