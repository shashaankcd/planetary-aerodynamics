# Upstream Data Provenance, Attribution, and Licensing Matrix

## 1. Atmospheric Datasets (`data/atmospheres/`)

| Dataset / Body | Source Archive / URL | Redistribution & Attribution |
| :--- | :--- | :--- |
| Earth (`COESA 1976`, `NRLMSIS 2.0`) | U.S. Standard Atmosphere 1976 (`NASA-TM-X-74335`); NRLMSIS 2.0 (`Emmert et al., 2021`) | Open scientific reference tables (`csv`) included; third-party PDF manuals excluded (cite by report/DOI). |
| Titan (`HASI V1.1`, `HP-SSA-HASI-2-3-4-MISSION-V1.1`) | `https://atmos.nmsu.edu/PDS/data/hphasi_0001/` | Joint NASA/ESA/ASI Huygens HASI archive; redistributed with detached `.LBL` headers, `ERRATA.TXT`, `HASI_ACC_L4_PRODUCTS.TXT`, and `HASI_DATASET.CAT`. Acknowledge the **ESA/ASI/UPD/OU HASI Team** (`Fulchignoni et al., 2005`). |
| Mars (`Pathfinder ASI/MET EDL DDR`, `MPFL-M-ASIMET-4-DDR-EDL-V1.0`) | `https://pds.nasa.gov/data/mpfl-m-asimet-4-ddr-edl-v1.0/` | NASA PDS public domain (`mars_pathfinder_edl_ddr.tab`, `.lbl`, `mpf_edlddrds.cat`). Reference radius: Ares Vallis landing site `R_LS = 3,389.72 km` (`Folkner et al., 1997`). |
| Venus (`Pioneer Venus Small Probe Entry`, `pv_sed_bundle`) | `https://pds-atmospheres.nmsu.edu/PDS/data/PDS4/pv_sed_bundle/` | NASA PDS public domain (`sas_{day,night,north}_mid_atm_state.csv` & PDS4 `.xml` labels). |
| Pluto (`New Horizons REX`, `nh_derived:plutosystem_atmospherics-v1.0`) | `https://pdssbn.astro.umd.edu/holdings/pds4-nh_derived:plutosystem_atmospherics-v1.0/` | NASA PDS public domain (`nh_pluto_rex_profile_{entry,exit}.tab` & PDS4 `.lblx` labels). |

## 2. CFD Reference Grids, Solver Provenance, and Excluded Materials

| Asset | Source & Checksum | Handling in Release |
| :--- | :--- | :--- |
| NASA TMR `2DN00` Family-I C-grids & CFL3D/Ladson Data | `https://tmbwg.github.io/turbmodels/naca0012numerics_val.html` | U.S. Gov (NASA Langley) public domain; `.p2dfmt.gz` (`L7..L4`), CFL3D SA (no-PV & PV) tables, and `tmr_CLCD_Ladson_expdata.dat` included alongside `scripts/convert_nasa_familyI_to_su2.py`. |
| Official Stanford SU2 `v8.6.0` | GitHub release `v8.6.0` (`SU2_v8.6.0_win64-omp.zip`, SHA-256 `4bc28b656def415b4d22c8274af2473dd719aa5ebfa6bc1c95c08b1bac26508c`; `SU2_CFD.exe` SHA-256 `01f22d0c9de2e9a5feea666f67adf3957f503d2e14ca6fd998a9a28a11417bf7`) | LGPL-2.1 binary **excluded** from repository and dataset ZIP; reproduce by downloading the official release asset from `github.com/su2code/SU2/releases/tag/v8.6.0`. |
| Completed `10 deg` NACA 0012 SU2 v8.6.0 Outputs (`L6/L5/L4`) | `cfd/naca0012_10deg_su2_v860/` | Text configurations (`config.cfg`), convergence histories (`history.csv` + `prior_stages/`), `forces_breakdown.dat`, `solver.log`, and `surface_flow.csv` included (`L6`: `rms[Rho]=-13.50, max y+=5.89`; `L5`: `rms[Rho]=-12.79, max y+=1.88`; `L4`: `rms[Rho]=-11.44, max y+=0.72`). Heavy `.vtu` and `restart*.dat/csv` binaries excluded for compact redistribution. |
| Copyrighted Third-Party Literature PDFs | Publisher / NASA NTRS reports (`NASA-TM-X-74335`, `NASA-TM-4074`, `Haus et al. 2016`, `AIAA G-003C`) | **Excluded** from redistribution; cited in manuscript bibliographies. |
