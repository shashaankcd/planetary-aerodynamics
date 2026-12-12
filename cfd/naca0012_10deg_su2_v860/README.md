# Official SU2 v8.6.0 10-Degree NACA 0012 Benchmark Outputs (`L6`, `L5`, `L4`)

This directory contains the configurations, cumulative convergence histories, force breakdowns, solver logs, and surface distributions (`surface_flow.csv`) for the NASA TMR `2DN00` $\alpha = 10^\circ$ benchmark ($M_\infty = 0.15, Re = 6\times 10^6, T_\infty = 300\,\mathrm{K}$, `ROE` $\kappa = 1/2$ U-MUSCL without slope limiters, `SA WITHFT2`, adiabatic wall, no point-vortex farfield correction).

## Compact Redistribution Notes
To keep the repository and Zenodo dataset archive compact (`< 15 MB`), generated `.su2` meshes and binary restart/solution files (`seed.dat`, `restart.dat`, `flow.vtu`) are excluded and can be regenerated deterministically as follows:

1. **Generate Natively Oriented SU2 Meshes (`0.0` wake gap):**
   ```bash
   python scripts/convert_nasa_familyI_to_su2.py --out-dir cfd/generated_meshes
   ```
   Copy the corresponding mesh into the case folder as `mesh.su2`:
   - `L6_14336/mesh.su2` <- `cfd/generated_meshes/nasa_familyI_L6_oriented.su2` (SHA-256 `9c046ae53f57398ad3b939a810c13b7f92cd4ca18cf55ca33db235930912e265`)
   - `L5_57344/mesh.su2` <- `cfd/generated_meshes/nasa_familyI_L5_oriented.su2` (SHA-256 `93f6986951502f36d7bc4b963c0715eb2e2aaf67e5d7f7fe60c5973be82b7fca`)
   - `L4_229376/mesh.su2` <- `cfd/generated_meshes/nasa_familyI_L4_oriented.su2` (SHA-256 `87c2f8d0ecc0aeec6ed2eac3bc02e39cc9d8e7675664ea9c72206969095ec65a`)

2. **Cold-Start vs. Staged Continuation Execution:**
   - **`L6_14336/` (`14,336` cells):** `config.cfg` runs directly from cold start (`RESTART_SOL= NO`, adaptive CFL `10 -> 500`), reaching $\log_{10}\mathrm{rms}[\rho] = -13.50$ at `1,667` iterations.
   - **`L5_57344/` (`57,344` cells):** Executed from cold start on `L5` across four adaptive-CFL continuation stages (`prior_stages/stage1..3_history.csv`: `1,200 + 1,500 + 600` iterations, copying `restart.dat -> seed.dat` between stages) followed by the final `1,500`-iteration `config.cfg` stage (`4,800` cumulative iterations, $\log_{10}\mathrm{rms}[\rho] = -12.79$). To run from scratch without `seed.dat`, set `RESTART_SOL= NO`, `CFL_NUMBER= 10.0`, `CFL_ADAPT_PARAM= ( 0.5, 1.05, 1.0, 500.0, 0.001, 0 )`, and `ITER= 4800`.
   - **`L4_229376/` (`229,376` cells, wall-resolved $\max y^+ = 0.72 \le 1$):** Executed from cold start on `L4` across five adaptive-CFL continuation stages (`prior_stages/stage1..4_history.csv`: `600 + 600 + 250 + 250 = 1,700` iterations) followed by the final `2,000`-iteration `config.cfg` stage (`3,700` cumulative iterations, $\log_{10}\mathrm{rms}[\rho] = -11.44$, $C_L = 1.09689, C_D = 0.01249$). To run from scratch without `seed.dat`, set `RESTART_SOL= NO`, `CFL_NUMBER= 10.0`, `CFL_ADAPT_PARAM= ( 0.5, 1.05, 1.0, 800.0, 0.001, 0 )`, and `ITER= 3700`.
