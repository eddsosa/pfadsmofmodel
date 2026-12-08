# README.md — PFAS–MOF Adsorption Modeling Suite

Copy everything below the line into a `README.md` in your repository root (same folder as `pfads_mof_modeling.py`, the notebooks and your CSV data files).

---

# PFAS–MOF Adsorption Modeling Suite 🧪

Python tools for the adsorption, kinetic, thermodynamic and interference analysis of **PFAS (PFOS/PFOA) on metal-organic frameworks (MOFs)**, supporting the development of a microfluidic impedance sensor for PFAS detection in water.

Developed within the SECIHTI postdoctoral project *"Estancias Posdoctorales por México 2026"* at CINVESTAV Unidad Monterrey — Deliverable 3: *Informe de evaluación de adsorción y modelado cinético-termodinámico*.

## Features

- **Kinetics** — pseudo-first-order (PFO), pseudo-second-order (PSO) and intraparticle diffusion (Weber–Morris) fits, with a t^0.5 diagnostic plot for film vs. intraparticle mass-transfer stages.
- **Isotherms** — nonlinear Langmuir, Freundlich and Sips fits per temperature (preferred over linearized forms), plus the Langmuir separation factor R_L (favorability check: 0 < R_L < 1).
- **Thermodynamics** — K_d = q_e/C_e per temperature → van't Hoff regression → ΔH°, ΔS° and ΔG° at 288/298/308 K, with an automatic chemisorption flag (|ΔH°| > 40 kJ/mol).
- **Interference** — percent change vs. control per interferent/level with the ±15% acceptance criterion (Cl⁻, CO₃²⁻, NO₃⁻, SO₄²⁻, phosphate, hardness ions, humic acid, short-chain PFAS).
- **Outputs** — publication-ready PNG figures and CSV summary tables (`model_summary.csv`, `interference_summary.csv`).
- **Demo mode** — runs on synthetic data out of the box to validate the pipeline before real measurements exist.

## Repository structure

```
.
├── pfads_mof_modeling.py      # standalone CLI script (fits + plots + CSV export)
├── kinetics.csv               # input: t_min, Ct_mg_L
├── isotherm.csv               # input: T_K, C0_mg_L, Ce_mg_L
├── interference.csv           # input: interferent, level, qe_mg_g
├── figures/                   # generated PNG plots
├── model_summary.csv          # generated: all fitted parameters, R², AIC
└── interference_summary.csv   # generated: % change vs control, pass/fail
```

A Jupyter/Colab notebook version (same models, cell by cell) accompanies this script.

## Installation

```bash
git clone <your-repo-url>
cd pfas-mof-modeling
pip install numpy scipy pandas matplotlib
```

Python ≥ 3.9 recommended.

## Usage

**Demo run (no data needed):**

```bash
python pfads_mof_modeling.py
```

**With your data:**

```bash
python pfads_mof_modeling.py --kinetics kinetics.csv \
                             --isotherm isotherm.csv \
                             --interference interference.csv \
                             --c0 10.0
```

**Important — batch constants:** edit `V_L` (solution volume, L) and `M_G` (MOF mass, g) at the top of the script to match your experimental batch. Defaults: V = 0.010 L, m = 0.005 g.

### Input file formats

| File | Required columns | Notes |
|---|---|---|
| `kinetics.csv` | `t_min`, `Ct_mg_L` | Residual concentration vs. time at fixed C₀ |
| `isotherm.csv` | `T_K`, `C0_mg_L`, `Ce_mg_L` | One row per concentration per temperature |
| `interference.csv` | `interferent`, `level`, `qe_mg_g` | Control rows must have `interferent = "control"` |

### Output files

| File | Content | Used in |
|---|---|---|
| `figures/kinetics_*.png` | PFO/PSO/WM fits + Weber–Morris diagnostic | Deliverable 3 §3 |
| `figures/isotherm_*.png` | Langmuir/Freundlich curves per temperature | Deliverable 3 §4 |
| `figures/vant_hoff_*.png` | van't Hoff plot (ΔH°, ΔS°) | Deliverable 3 §5 |
| `model_summary.csv` | Fitted parameters, R², AIC for every model | Manuscript SI, D3 tables |
| `interference_summary.csv` | % change vs. control, ±15% pass/fail | Deliverable 3 §6 |

## Methodological notes

- Nonlinear fitting (`scipy.optimize.curve_fit`, bounded) is preferred over the classic linearized Langmuir/Freundlich forms; model selection by lowest AIC.
- Thermodynamics use K_d = q_e/C_e; for saturating isotherms, filter to the linear (low-C_e) region before analysis.
- Phosphate is excluded from the assay matrix (chelates Fe³⁺/Cr³⁺ sites); interference is still quantified for 0.01–1 mM phosphate as a known limitation.
- Units throughout: concentrations in mg/L, q in mg/g, time in minutes, T in K.

## Project context

This analysis supports a low-cost microfluidic platform (graphite-HPMC printed electrodes, PMMA laser-cut channels, PET/PSA lamination) with functionalized MOFs (Cr-MIL-101 primary; NH₂-MIL-88B(Fe) contingency) as the recognition layer and electrochemical impedance spectroscopy as the primary readout, with a parallel carbon-dot optical line. Benchmark prior art: 0.5 ng/L PFOS by Cr-MIL-101 microfluidic impedance sensing (Cheng et al., *ACS Appl. Mater. Interfaces*, 2020).

## Roadmap

- [ ] Integrate real Cr-MIL-101 batch data (pending MOF characterization gate)
- [ ] EIS calibration module: impedance vs. PFOS concentration, LOD = 3σ/k
- [ ] Carbon-dot fluorescence array analysis (differential quenching)
- [ ] Export figures in journal-ready formats (600 dpi TIFF, vector PDF)

## License

MIT (or the license required by CINVESTAV for results generated under SECIHTI funding).

## Contact

Juan Eduardo Sosa — CINVESTAV Unidad Monterrey
SECIHTI "Estancias Posdoctorales por México 2026"