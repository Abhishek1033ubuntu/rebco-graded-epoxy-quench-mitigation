# REBCO Graded Epoxy and Quench Mitigation Study

[![AI Collaboration: Google Gemini](https://img.shields.io/badge/AI%20Collaboration-Google%20Gemini-blue)](#)
[![Support via PayPal](https://img.shields.io/badge/Support-PayPal-00457C?logo=paypal)](https://www.paypal.me/Abhishek1033ubuntu) 
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24692479-blue?style=for-the-badge&logo=zenodo&logoColor=white)](https://doi.org/10.5281/zenodo.24692479)  

## 1. Real-World Case Context & International Benchmarks

High-temperature superconducting (HTS) magnets wound with Rare-Earth Barium Copper Oxide (REBCO) coated conductors enable compact, ultra-high magnetic fields (15 T to 30+ T) for next-generation particle accelerators, compact fusion tokamaks, and high-field NMR systems. However, scaling REBCO coils under extreme Lorentz stresses exposes a critical failure mode: localized mechanical micro-cracking in the impregnating epoxy and sudden magnetic flux jumps can deposit milli-joule to mega-joule-per-cubic-meter thermal spikes that trigger irreversible conductor burnout before conventional quench detectors respond.

Relevant international high-field REBCO magnet and quench-protection programs addressing these challenges include:

- **CERN High-Field Magnets (HFM) & CLIQ Quench Protection Program:** Development of Coupling-Loss Induced Quench (CLIQ) systems and HTS accelerator magnet insulation architectures ([https://hfm.web.cern.ch/](https://hfm.web.cern.ch/) | [https://cliq.web.cern.ch/](https://cliq.web.cern.ch/)).
- **MIT Plasma Science and Fusion Center (PSFC) — SPARC Toroidal Field Model Coil (TFMC):** High-field REBCO magnet engineering, no-insulation / partially-insulated turn-to-turn current sharing, and quench resilience ([https://www.psfc.mit.edu/sparc](https://www.psfc.mit.edu/sparc)).
- **National High Magnetic Field Laboratory (NHMFL / MagLab) — 32 T All-Superconducting Magnet:** Cryogenic resin impregnation, delamination mitigation, and REBCO coil quench protection ([https://nationalmaglab.org/](https://nationalmaglab.org/)).
- **ITER Organization — Superconducting Magnet Systems:** Cryogenic electrical insulation standards, vacuum pressure impregnation (VPI), and fast energy extraction benchmarks ([https://www.iter.org/mach/Magnets](https://www.iter.org/mach/Magnets)).

---

## 2. The Core Engineering Challenge

Designing a potting and quench-protection architecture for high-field REBCO coils requires resolving four conflicting physical constraints simultaneously:

1. **Cryogenic Thermal Contraction Mismatch (300 K to 4.2 K):** Unfilled epoxy contracts by ~10,500 ppm upon cooling to liquid-helium temperatures, whereas REBCO/Hastelloy tape contracts by ~2,850 ppm. Differential shrinkage builds interfacial shear stress that initiates resin micro-cracking under electromagnetic Lorentz loads.
2. **Low Transverse Heat Draining:** Pure polymer matrices have low thermal conductivity (~0.22 W/m·K), trapping localized flux-jump or crack-slip heat inside the tape stack and pushing temperature past the current-sharing threshold (T_cs = 34 K).
3. **Impregnation Viscosity Ceiling:** Adding high volume fractions of ceramic fillers reduces thermal contraction and raises conductivity, but causes exponential viscosity growth (Krieger-Dougherty behavior) that blocks vacuum pressure impregnation (VPI) flow into narrow inter-turn gaps.
4. **Capacitive & Surge Impedance Control:** High-permittivity fillers increase turn-to-turn capacitance (C_turn), lowering characteristic surge impedance (Z0) during fast current ramping or quench dump transients.

---

## 3. Step-by-Step Iterative Trial-and-Error Methodology

Rather than assuming an idealized single material, this study used a structured, iterative simulation workflow in Python to uncover physical bottlenecks and refine the architecture step by step:

### Iteration 1: Uniform Single-Layer Filler Screening (`h-BN` + `AlN` + `ZrW2O8`)
- **Hypothesis:** Blending hexagonal boron nitride (h-BN), aluminum nitride (AlN), and negative-CTE zirconium tungstate (ZrW2O8) uniformly into an epoxy matrix could satisfy CTE matching, thermal conductivity, permittivity, and viscosity simultaneously.
- **Finding & Bottleneck:** Monte Carlo screening across 13,808 uniform formulations showed **0 strict feasible candidates**. Formulations that reduced CTE mismatch toward ~1,900 ppm required >51% total filler loading, driving viscosity to 25-45 Pa·s—far above the 2.5 Pa·s VPI flow limit.

### Iteration 2: Two-Layer Mesh-Infiltrated Graded Stack (`optimize_graded_epoxy.py`)
- **Hypothesis:** Splitting the potting volume into a **two-layer graded architecture**—an inner CTE/low-permittivity buffer layer (`w_inner`) and an outer high-conductivity heat-drain layer (`1 - w_inner`) linked by controlled outer-to-inner mesh infiltration (`mesh_infil`)—decouples interfacial strain control from outer heat extraction.
- **Finding & Sweet-Spot Identification:** Evaluating 11,906 graded pairs confirmed that mesh-bridged grading consistently outperforms uniform baselines on quench stability margin while keeping effective dielectric permittivity near 4.00-4.15. Introducing a composite sweet-spot penalty isolated balanced candidates such as **Row 1** (`w_inner = 0.79`, `k_eff = 1.058 W/m·K`, `epsilon_r = 4.045`, viscosity `6.24 Pa·s`) and **Row 3** (`w_inner = 0.26`, `mesh_infil = 0.11`, `k_eff = 1.645 W/m·K`, `epsilon_r = 4.131`).

### Iteration 3: Transient Hotspot Runaway Test (Passive Epoxy Alone)
- **Hypothesis:** High effective thermal conductivity in Row 3 (`1.645 W/m·K`) might passively drain a localized 6.5 MJ/m3 micro-crack / flux-jump heat spike fast enough to prevent thermal runaway.
- **Finding & Physical Limit:** Transient electro-thermal simulation revealed that passive graded epoxy cuts peak runaway temperature by more than half compared to unfilled epoxy (138.4 K vs. 328.3 K at 450 A, and 394.2 K at 800 A), **but cannot prevent thermal runaway alone** once continuous Joule heating (I^2 * R) begins above T_cs = 34 K.

### Iteration 4: Coupled Defense — Graded Epoxy + Radial Current Bypass + Fast CLIQ (`simulate_quench_mitigation.py`)
- **Hypothesis:** Coupling **Row 3 graded epoxy** with **radial turn-to-turn current bypass** (shunting 35% of local current across resistive/metal-interlayer paths above T_cs) and **fast CLIQ energy extraction** (1.0 ms trigger, 6.0 ms current decay) achieves full high-current quench recovery.
- **Verified Solution (800 A Operating Current, 20 K Bath):**
  - **Row 3 Graded Epoxy Only:** Thermal runaway to **394.16 K**.
  - **Row 3 + 35% Radial Bypass Only:** Limits temperature rise to **178.08 K**, but remains stalled in a resistive normal state.
  - **Row 3 + 35% Radial Bypass + Fast CLIQ (1.0 ms):** Arrests hotspot temperature at **135.60 K**, pulls the conductor back below T_cs = 34 K within ~8.2 ms, and restores full cryogenic recovery (**20.05 K** by 15 ms), while maintaining predictable turn-to-turn surge impedance (Z0 = 29.52 Ohm, C_turn = 975.4 pF/m) and measurable hotspot detection voltage across the 5 mm disturbance zone.

---

## 4. Repository Structure & Execution

```text
rebco-graded-epoxy-quench-mitigation/
├── README.md
├── REFERENCES.md
├── CITATION.cff
├── LICENSE
└── src/
    ├── optimize_graded_epoxy.py
    ├── simulate_quench_mitigation.py
    ├── (sweep_cliq_trigger_times)simulate_quench_mitigation.py
    └── (V_hotspot_mV) simulate_quench_mitigation.py
```

Run the modules in Google Colab or a local Python environment (numpy, pandas, matplotlib):

```Bash
python src/optimize_graded_epoxy.py
python src/simulate_quench_mitigation.py
```
(Note: Because the two variant filenames in src/ include spaces and parentheses, quote them when running from a shell or import them directly in Python/Colab.)

---

## 5. Author & Intellectual Property Notes

Author: Abhishek Singh | UIDAI: 9414 9122 9013

ORCID: https://orcid.org/0009-0004-6913-096X

GitHub: https://github.com/Abhishek1033ubuntu

Affiliation: Independent Researcher

References Policy: Literature references are withheld from public repository documentation to protect intellectual property; see REFERENCES.md for request details.

Disclaimer: All simulation models use parameterized lumped electro-thermal and composite mixing laws intended for numerical exploration and pre-experimental screening.
