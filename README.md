# Planetary Aerodynamics: Boundary Screening, Dimensional Scaling Analysis, and SU2 NACA 0012 Benchmark Suite

[![License: MIT + CC-BY-4.0](https://img.shields.io/badge/License-MIT%20(Code)%20%7C%20CC--BY--4.0%20(Data%2FDocs)-blue.svg)](LICENSE)
[![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-blue.svg)](requirements.txt)
[![SU2 v8.6.0](https://img.shields.io/badge/SU2-v8.6.0-orange.svg)](https://github.com/su2code/SU2/releases/tag/v8.6.0)

Standalone verification code, primary NASA PDS / ESA PSA atmospheric profiles, NASA TMR `2DN00` NACA 0012 Family-I grids, deeply converged SU2 v8.6.0 $10^\circ$ benchmark outputs, `pytest` reproducibility suite, and LaTeX manuscript sources (`Preprint v1.0`) for two companion preprints by **Shashaank CD** (MIT Manipal / MAHE).

---

## Companion Preprints & Zenodo Deposits

*Replace the `PENDING_*` placeholders below after uploading the separated packages in `zenodo_deposits_20261212/` and connecting this repository to Zenodo.*

| Resource | Category | Date | Target Filename / Link | Zenodo DOI |
| :--- | :--- | :--- | :--- | :--- |
| **Paper 1 Preprint (v1.0)** | Zenodo Publication (`preprint`) | 2026-12-12 | `Preprint_Paper1_Generalized_Planetary_Aerodynamic_Boundaries_v1.pdf` | `PENDING_PAPER1_ZENODO_DOI` |
| **Paper 2 Preprint (v1.0)** | Zenodo Publication (`preprint`) | 2026-12-12 | `Preprint_Paper2_Cross_Planetary_Aerodynamic_Similarity_NACA0012_v1.pdf` | `PENDING_PAPER2_ZENODO_DOI` |
| **Verification Dataset (v1.0)** | Zenodo Dataset (`dataset`) | 2026-12-12 | `planetary_aerodynamics_verification_dataset_v1.zip` | `PENDING_DATASET_ZENODO_DOI` |
| **Software Repository (v1.0.0)** | GitHub Release / Software | 2026-12-12 | `https://github.com/YOUR-USERNAME/planetary-aerodynamics` | `PENDING_GITHUB_ZENODO_DOI` |

---

## Verified Scope vs. Scoped Future Work

### Paper 1: Generalized Planetary Aerodynamic Influence Boundaries (December 2026)
- **Completed in Preprint v1.0:**
  - Radial lift–centrifugal equipartition ($\Lambda_L = R_p + h$, $V_{\mathrm{eq}} = V_{\mathrm{orb}}/\sqrt{2}$) with explicit tangential thrust–drag qualification ($T = D$).
  - Exact hydrostatic non-isothermal closure identity $E_H$ verified to **$-0.59\,\mathrm{m}$** on the 161-knot `COESA US76` profile ($h_K^{\mathrm{real}} = 76.6609\,\mathrm{km}$, $h_K^{\mathrm{iso}} = 89.2861\,\mathrm{km}$).
  - Analytical $Kn_\infty(h_K) \propto [(m/A)L_{\mathrm{char}}]^{-1}$ scaling explaining why Macro vehicles ($m/A = 100\,\mathrm{kg/m^2}, L_{\mathrm{char}} = 2.0\,\mathrm{m}$) remain continuum ($Kn_\infty < 10^{-3}$) whereas every Micro vehicle ($5\,\mathrm{kg/m^2}, 0.15\,\mathrm{m}$) inverts into slip/transitional flow ($Kn_\infty = 0.040\text{--}0.252$) across Earth (`NRLMSIS 2.0`), Venus (`Pioneer Venus`), Mars (`Pathfinder`), Titan (`HASI V1.1`), and Pluto (`New Horizons REX`, common entry/exit $r_K = 1{,}265.204\,\mathrm{km}$, no Macro root).
  - Primary archive analysis establishing why Titan HASI entry crossings ($350.02 / 504.27\,\mathrm{km}$) lack public Kalman covariance (`HASI_L4_ACCD_ALT_VEL` covers $0\text{--}148.63\,\mathrm{km}$ only; $\pm 10\%\,\rho$ brackets are sensitivity scenarios).
- **Future Work:**
  - Global planetary climatology ensembles (MarsGRAM / TitanGRAM / VenusGRAM / GCMs).
  - Full entry-phase $(\rho, h)$ error-covariance propagation for Titan and resolution of `DATASET.CAT` trajectory discrepancies.
  - Rarefied DSMC / kinetic Boltzmann $C_L(Kn_\infty)$ modeling for Micro crossings ($Kn_\infty > 0.01$).

### Paper 2: Cross-Planetary Aerodynamic Similarity of the NACA 0012 Airfoil (December 2026)
*Subtitle: Dimensional Scaling Analysis, Numerical V\&V Protocol, and $10^\circ$ Benchmark Verification*
- **Completed in Preprint v1.0:**
  - Exact nonlinear isentropic $\gamma$ derivative (`+4.54%` Earth $\to$ Mars, `+9.56%` Earth $\to$ Venus in $|dC_p/dM|$ at $M_\infty=0.50, M=0.80$), dimensionless Sutherland $\widetilde{S}_\mu$, Peng–Robinson compressibility ($Z = 1.0083$ Venus surface; $0.9633$ Titan pure $\mathrm{N_2}$), and oblique-shock attachment limits ($M_{\mathrm{attach}} = 1.332\text{--}1.452$ at $\alpha = 4^\circ$).
  - EOS-consistent planetary surface reference states across Earth, Mars, Venus, Titan, Pluto ($\rho_0 = 8.423\times 10^{-5}\,\mathrm{kg/m^3}, Re = 329.26$), and Mercury.
  - Solver conditioning protocol for cross-planetary SU2 workflows (real-gas viscosity coupling, cold-started `ROE`/`SA WITHFT2`/`FGMRES`/`ILU`, natively oriented C-grid conversion with $0.0$ wake gap).
  - Deeply converged $\alpha = 10^\circ$ NACA 0012 verification ($M_\infty=0.15, Re=6\times 10^6$) in official SU2 `v8.6.0` on NASA Family-I C-grids:
    - `L6` (14,336 cells, 1,667 iters): $\log_{10}\mathrm{rms}[\rho] = -13.50$, $C_L = 1.08102$, $C_D = 0.01638$, $\max y^+ = 5.89$ ($47/128 > 1$).
    - `L5` (57,344 cells, 4,800 cum. iters): $\log_{10}\mathrm{rms}[\rho] = -12.79$, $C_L = 1.09614$, $C_D = 0.01319$, $\max y^+ = 1.88$ ($51/256 > 1$).
    - `L4` (229,376 cells, 3,700 cum. iters): $\log_{10}\mathrm{rms}[\rho] = -11.44$, $C_L = 1.09689$, $C_D = 0.01249$, $\max y^+ = 0.72$ ($0/512 > 1$, **wall pass**), final-300 $C_D$ span $0.0444\%$, within **$+0.99\%$** ($+1.22$ counts) of matched no-PV NASA CFL3D (`0.01237`), assessed separately against NASA TM-4074 free/grit-tripped data.
- **Future HPC/Cloud Work:**
  - Wall-resolved multi-grid Celik GCI (`L3` 917k and `L2` 3.67M cells).
  - Full cross-planetary execution of acceptance Gates 1–5 (`SST-LM` on NACA 0012-34, `PR_GAS`, Pluto $Re=329$, and resolved supersonic diamond polars).

---

## Repository Structure

```text
├── data/
│   ├── atmospheres/         # Earth US76/NRLMSIS2, Titan HASI, Mars MPF, Venus PV, Pluto REX
│   ├── cfd_references/      # NASA TMR Family-I grids (.p2dfmt.gz), CFL3D tables, Ladson exp. data
│   └── verified_results/    # Regenerable JSON outputs & primary atmospheric provenance notes
├── cfd/
│   └── naca0012_10deg_su2_v860/  # Official SU2 v8.6.0 L6/L5/L4 configs, histories, surfaces, logs
├── scripts/                 # Standalone verification, mesh conversion, and figure/table generators
├── manuscripts/
│   ├── paper_1/             # Preprint v1.0 LaTeX, compiled PDF, and vector figures/tables
│   └── paper_2/             # Preprint v1.0 LaTeX, compiled PDF, and vector figures/tables
├── tests/                   # Automated pytest verification suite
└── docs/                    # Upstream data provenance & licensing matrix
```

---

## Quick-Start Reproducibility

```bash
python -m pip install -r requirements.txt

# 1. Verify atmospheric boundaries, closure error, analytical scaling, & CFD logs
python scripts/verify_paper1_atmospheres.py
python scripts/verify_paper2_analytics.py
python scripts/generate_paper1_assets.py
python scripts/generate_paper2_assets.py

# 2. Run automated verification suite
pytest -v

# 3. Convert NASA TMR Family-I PLOT3D C-grids to natively oriented .su2 meshes
python scripts/convert_nasa_familyI_to_su2.py --out-dir cfd/generated_meshes

# 4. Compile standalone LaTeX PDFs (run 3 passes inside each paper directory)
cd manuscripts/paper_1 && pdflatex -interaction=nonstopmode Preprint_Paper1_Generalized_Planetary_Aerodynamic_Boundaries_v1.tex
cd ../paper_2 && pdflatex -interaction=nonstopmode Preprint_Paper2_Cross_Planetary_Aerodynamic_Similarity_NACA0012_v1.tex
```

---

## Attribution & License
- **Code** (`scripts/`, `tests/`, `cfd/**/config.cfg`): **MIT License**.
- **Data, Figures, & Preprint Texts** (`data/verified_results/`, `manuscripts/`, `docs/`): **CC-BY-4.0**.
- Primary planetary archives remain under NASA PDS / ESA PSA / NASA TMR terms; Cassini–Huygens HASI V1.1 requires crediting the **ESA/ASI/UPD/OU HASI Team**. See [`docs/PROVENANCE_AND_LICENSING.md`](docs/PROVENANCE_AND_LICENSING.md).
