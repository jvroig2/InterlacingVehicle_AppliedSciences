# Interlaced Implementation of Robust Controllers for Lateral Guidance in Autonomous Ground Vehicles: A Study of Dynamic Partitioning Criteria

Supplementary code and data for the article:

> J. V. Roig Roig, J. M. Salt Ducaju and J. Salt Llobregat, "Interlaced Implementation of Robust Controllers for Lateral Guidance in Autonomous Ground Vehicles: A Study of Dynamic Partitioning Criteria", *Applied Sciences*, 2026, 16 (manuscript ID: applsci-4718040). DOI: [TO COMPLETE when assigned by MDPI]

Repository: <https://github.com/jvroig2/InterlacingVehicle_AppliedSciences>

## 1. Overview

This repository contains the MATLAB scripts and exported result tables used in the article. The study starts from a fixed 11th-order discrete robust controller obtained by mu-synthesis for the yaw-rate loop of a linear bicycle model (Zhang model, uncertain longitudinal speed `vx` in [4, 20] m/s, nominal 10 m/s). The controller is implemented with a real block-diagonal modal realization (nine blocks S1-S9: seven scalar and two conjugate-pair blocks) and interlaced (I2O2, via lifting). The contribution is a reproducible procedure to select and verify interlaced modal partitions, not a new synthesis method or interlacing architecture.

The scripts cover:

- lifted (periodic) internal stability for modal partitions and four ranking criteria (N = 4, ..., 8);
- sensitivity (S) and complementary sensitivity (T) peaks of the lifted closed loop;
- common-gain and physical actuation-delay margins;
- step tracking (4, 10, 20 m/s, all initial phases), varying reference and disturbance rejection;
- arithmetic cost (multiplications and additions per base sampling period);
- Pareto analysis of workload versus performance (26 candidates).

Base period: T = 0.01 s (ZOH discretization). **SR** is the single-rate reference implementation; **RegNT** is the whole controller rediscretized at period N·T with the output held; **IL** denotes interlaced configurations (N slow stages, one indivisible modal block per stage).

### Ranking criteria (priority for the fast part)

| # | Criterion | Label in the data | Ordering |
|---|-----------|-------------------|----------|
| 1 | Pole modulus | `Modal speed` | ascending |
| 2 | Static gain | `Static gain` | descending |
| 3 | First Markov parameter (CB coupling) | `CB coupling` | descending |
| 4 | Largest blockwise Hankel singular value | `Hankel HSV` | descending |

### Main result reproduced by the code

For the case studied, CB with N = 7 reduces mean and peak arithmetic workload by 63.59 % and 53.23 % (22.57 and 29 operations versus 62 for SR), with worst combined step-index degradation of 0.856 %, maximum sensitivity peak 1.1118 (SR: 1.0858), minimum gain margin 35.14 dB (SR: 34.72 dB) and minimum physical delay tolerance 599.6 ms (SR: 610.2 ms). All 1701 SR/IL base cases are stable. The rankings are controller-specific and must be recomputed for each reference controller.

## 2. Requirements

- MATLAB R2016b or later.
- Control System Toolbox (including `dlyap`, `getPeakGain`).
- Robust Control Toolbox (`ureal`, `usubs`, `ucover`, `musyn`, `robuststab`).
- No additional toolbox is needed for the cost counting.
- The nominal step responses of SR, RegNT (N = 7) and CB (N = 7) were additionally cross-checked with a block-based Simulink implementation (differences below 3e-6 rad/s in yaw rate and 5e-7 rad in steering). The Simulink model is not part of the scripts listed here. [TO COMPLETE: add the model file if it is published]

## 3. Repository contents

### 3.1 MATLAB scripts

| Script | Description |
|--------|-------------|
| `diseny_mu_cocheZhang.m` | Plant and controller design. Builds the uncertain Zhang vehicle model (m = 995 kg, Iz = 1760 kg m², a = 1.233 m, b = 1.327 m, l = 2.56 m, Caf = 41e3 N/rad, Car = 47e3 N/rad, vx in [4, 20] m/s), covers the uncertainty with `ucover`, defines weights `Wp` and `Wu`, synthesizes `K` with `musyn` (mixed-mu), discretizes it (Tustin/ZOH, T = 0.01 s) and checks the spectral radius over the speed range. The ZOH discretization with the order-11 controller is kept (`datosv1`). Provides `K`, `Pn`, `Punc`. |
| `estabilidad_lifting_interlacing.m` | Lifted stability of the I2O2 interlacing (output before state update, fast D term, one active slow group per phase, memory per slow contribution). Optional speed sweep. |
| `estabilidad_lifting_barrido_velocidades.m` | Variant that sweeps the longitudinal speed (needs `Punc` with uncertain `vx`). |
| `estabilidad_lifting_particiones_modales.m` | Lifted stability for general modal partitions: one slow modal block (real or conjugate pair) active per phase, one scalar held output per block. Produces the validated discrete modal realization (`Am_IL`, `Bm_IL`, `Cm_IL`, `Dm_IL`, `bloques_IL`, `Ts_IL`). |
| `indicadores_ranking_modal.m` | Article Tables 2 and 3: pole modulus, static gain, first Markov parameter and blockwise HSV, and the four fast-priority rankings. Optional CSV export. |
| `estabilidad_cuatro_criterios.m` | Periodic stability of the partitions given by the four rankings (the first nb-N blocks are fast; the N remaining are updated in decreasing priority order; D is always fast). Reuses the validated modal matrices. |
| `sensibilidad_lifting.m` | H-infinity (induced l2) peaks of the lifted S and T over the speed grid. |
| `margenes_estabilidad_lifting_v2.m` | Common-gain and exact physical actuation-delay margins, studied separately (no Pade approximation, no scalar phase margin). |
| `prestaciones_cuatro_criterios.m` | Step performance for the four modal criteria (ZOH plant, samples k = 0..kf). |
| `prestaciones_indicadores_fases.m` | Time-domain indicators and sensitivity to the initial clock phase (phases f = 0..N-1). |
| `prestaciones_incertidumbre.m` | Performance under speed uncertainty and phase, including RegNT. |
| `prestaciones_referencia_perturbacion.m` | Sinusoidal reference (amplitude 0.1 rad/s, 0.2 Hz, 20 s) and input-disturbance rejection (0.01 rad step at 10 s), nominal plant, N = 7, 8, SR and RegNT, all clock phases. |
| `coste_computacional_interlacing.m` | Arithmetic cost of SR and IL modal implementations (real multiplications and additions counted separately). Produces `tablaCoste_CA` and `tablaCosteRegNT_CA`. |
| `analisis_pareto_interlacing.m` | Pareto analysis over 26 candidates (1 SR, 20 IL, 5 RegNT). Runs no simulations; merges cost, performance and robustness tables and exports the files in 3.2 and 3.3. |

### 3.2 Result tables (CSV)

| File | Description |
|------|-------------|
| `pareto_datos_integrados.csv` | Integrated table of the 26 candidates: operation counts and savings, `CosteMedio`, `CostePico`, `Jmax`, `JErelMax`, `JUrelMax` (worst case normalized to SR = 1 over 4, 10, 20 m/s and all phases), S/T peaks, gain margin (`GainUpperMin`, `GainUpperMin_dB`), delay margin (`DelayMin_ms`), degradation percentages and Pareto flags. Robustness columns are `NaN` for RegNT. |
| `pareto_resumen.csv` | Summary of the six analyses: number of candidates, number of non-dominated points and their IDs. |
| `pareto_frente_1.csv` ... `pareto_frente_6.csv` | Non-dominated configurations of each analysis (same columns as the integrated table). |

Objective sets: (1) mean cost and `Jmax`; (2) peak cost and `Jmax`; (3) mean cost, `JEmax` and `JUmax`. Each set is analysed over all 26 candidates and over SR + IL (21 candidates). Over SR + IL the three analyses give the same six non-dominated IDs (21, 15, 14, 8, 7, 1), which correspond to SR, Gain N = 4, Gain N = 5, CB N = 6, CB N = 7 and HSV N = 8 in the article. Including RegNT gives 11 non-dominated candidates for the mean-cost analyses and six for the peak-cost analysis. Candidates with ID < 0 are RegNT; ID = 1 is SR.

| File | Objectives | Candidates |
|------|-----------|------------|
| `pareto_frente_1.csv` | mean cost, Jmax | All |
| `pareto_frente_2.csv` | mean cost, Jmax | SR + IL |
| `pareto_frente_3.csv` | peak cost, Jmax | All |
| `pareto_frente_4.csv` | peak cost, Jmax | SR + IL |
| `pareto_frente_5.csv` | mean cost, JEmax, JUmax | All |
| `pareto_frente_6.csv` | mean cost, JEmax, JUmax | SR + IL |

### 3.3 Data files not included (size limits)

| File | Content |
|------|---------|
| `pareto_interlacing_resultados.dat` | MATLAB binary (saved as `.mat`, renamed `.dat`): `tablaPareto_PA`, `frentes_PA`, `tablaResumenPareto_PA`, `validacion_PA`, `incluirError_PA`, `tol_PA`. |
| `revision_applied_sciences_tablas.dat` | MATLAB binary (saved as `.mat`) with the tables needed to redo the article: `tablaCoste_CA`, `tablaCosteRegNT_CA`, `tablaPeor_PI`, `tablaSensPeor_SL`, `tablaMargenesPeor_ME`, `tablaPareto_PA`, `frentes_PA`. |

To use them, copy both files to the working folder, rename them with the `.mat` extension and load them:

```matlab
copyfile('revision_applied_sciences_tablas.dat', 'revision_applied_sciences_tablas.mat');
load('revision_applied_sciences_tablas.mat');
```

They are available on request from the corresponding author (see Section 7). [TO COMPLETE: add an external repository link, e.g. Zenodo, if one is created]

## 4. Execution order

The scripts share the MATLAB workspace. Do not use `clear` between them (`diseny_mu_cocheZhang.m` starts with `clear`).

1. `diseny_mu_cocheZhang.m` (provides `K`, `Pn`, `Punc`)
2. `estabilidad_lifting_particiones_modales.m` (optionally `estabilidad_lifting_interlacing.m` and `estabilidad_lifting_barrido_velocidades.m`)
3. `indicadores_ranking_modal.m` (Tables 2 and 3)
4. `estabilidad_cuatro_criterios.m` (Table 6)
5. `sensibilidad_lifting.m`
6. `margenes_estabilidad_lifting_v2.m`
7. `prestaciones_cuatro_criterios.m`
8. `prestaciones_indicadores_fases.m` (with `Tend_PT = 10` and `faseInicial_PT = 0`)
9. `prestaciones_incertidumbre.m` (Table 7)
10. `prestaciones_referencia_perturbacion.m` (Table 8)
11. `coste_computacional_interlacing.m` (Table 4)
12. `analisis_pareto_interlacing.m` (Tables 9 and 10, Figure 7; exports CSV and MAT files)

Step 12 needs `tablaCoste_CA`, `tablaCosteRegNT_CA`, `tablaPeor_PI`, `tablaSensPeor_SL` and `tablaMargenesPeor_ME` in the workspace; they can be loaded from `revision_applied_sciences_tablas`.

Main options (top of each script): `figuras_*` and `exportar_*` switches, `Tend_*`, tolerances (`tol_PA = 1e-10`, `tol_RP = 1e-8`) and `incluirError_PA` (`true` also counts the tracking-error subtraction).

### Evaluation conditions

| Analysis | Conditions |
|----------|-----------|
| Stability and sensitivity | 81 speeds in [4, 20] m/s; SR and 20 IL candidates (1701 cases) |
| Step tracking | 4, 10, 20 m/s; all phases of each IL and RegNT candidate, plus SR (453 cases); 0-10 s |
| Varying reference / input disturbance | Nominal speed; N = 7, 8; all phases; SR and RegNT |
| Gain and delay margins | 41 speeds in [4, 20] m/s; SR and 20 IL candidates (861 cases) |
| Arithmetic cost and Pareto | 26 candidates: SR, 20 IL, 5 RegNT |

## 5. Reproducibility notes

- The random generator is seeded (`rng('default')`) in the design script for repeatable uncertainty sampling.
- The reference controller is synthesized once and held fixed in all comparisons.
- Results are normalized to the single-rate controller (SR = 1).
- Cost model: SR needs 37 multiplications and 25 additions per base period (62 operations); a scalar block needs 3 multiplications and 1 addition, a conjugate-pair block 8 multiplications and 5 additions. The tracking-error subtraction is excluded unless `incluirError_PA = true`. The instrumented scalar recurrence reproduced the analytical counts in all 755 test steps (maximum output discrepancy about 4.16e-17).
- Numerical checks reported in the article: modal vs. original controller frequency response about 1.68e-11; open/closed-loop lifted discrepancy 4.05e-13.
- Margins and worst cases are first-detected boundaries on finite grids, not analytical certificates for the continuous uncertainty set. No hardware timing, cache or WCET claims are made.
- Pareto fronts are discrete sets; intermediate realizations that were not evaluated are not implied, and ties are not removed.

## 6. Citation

If you use this code or data, please cite the article:

```bibtex
@article{Roig2026Interlaced,
  author  = {Roig Roig, Jos{\'e} Vicente and Salt Ducaju, Juli{\'a}n Mauricio and Salt Llobregat, Juli{\'a}n},
  title   = {Interlaced Implementation of Robust Controllers for Lateral Guidance in Autonomous Ground Vehicles: A Study of Dynamic Partitioning Criteria},
  journal = {Applied Sciences},
  year    = {2026},
  volume  = {16},
  note    = {Manuscript ID applsci-4718040. DOI to be completed}
}
```

## 7. Funding, license and contact

Funding: MICIU/AEI/10.13039/501100011033 and FEDER, UE, grant PID2023-151755OB-I00.

License: the manuscript is submitted under CC BY. [TO COMPLETE: choose the code license, e.g. MIT]

Authors and affiliations:

- Jose Vicente Roig Roig: Department of Systems and Control Engineering, Universitat Politecnica de Valencia, Camino de Vera s/n, 46022 Valencia, Spain.
- Julian Mauricio Salt Ducaju: Institute of Industrial Control Systems and Computing (AI2), Universitat Politecnica de Valencia, Cami de Vera s/n, 46022 Valencia, Spain.
- Julian Salt Llobregat: both affiliations above.

Contact: [TO COMPLETE: confirm corresponding author e-mail; the addresses extracted from the manuscript are vicente.roig@upv.es and jsalt@upvnet.upv.es]
