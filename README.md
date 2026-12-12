# Outage durations in time-varying fading channels — reproducibility code

R code and numerical results for the manuscript

> J. M. Zúñiga Núñez, R. Barrera, and D. Salinas Arizmendi,
> "Outage Durations in Time-Varying Fading Channels: A Scaling-Law Dichotomy Between Diffusive and Band-Limited Doppler Models,"
> submitted to *IEEE Transactions on Communications*.

The scripts compute, simulate and compare the outage duration with hysteresis `D`
for (M1) Ornstein–Uhlenbeck multipath gains (total power = CIR / squared Bessel diffusion),
(M2) Clarke/Jakes band-limited Doppler, and (M3) Clarke with diffusive phases, and
the survival-time unavailability `p_blk(T)`.

## Versions

* **Current `main` (2026-12-10)**: v2 plus `ic_pblk_batch_means.R`, which gives batch-means standard errors
  for the simulated Jakes unavailability and 95% confidence intervals for the OU/Jakes ratios quoted in
  Section VII and Table III. No other script or result changed.
  Note (2026-12-12): the batches assign each batch a time proportional to its number of outages, because the
  stored simulations do not keep onset times, so the batch-means error omits the variability of the outage rate.
  This component is negligible: at −20 dB (P = 1) the rate varies by 0.28% across the four independent runs,
  and the between-run relative standard errors (0.11, 0.19, 0.31 at 10, 12, 15 mean durations) agree with the
  batch-means ones (0.11, 0.16, 0.29). See the header of `ic_pblk_batch_means.R`.
* **v2** (git tag/release `v2`): corrected (M3) generator. The scattered-phase Lorentzian spectrum is now
  integrated over each DFT bin with its exact aliased (periodized) form, so the increment variance of
  the simulated gains matches the target; the previous truncated spectrum gave about 77% of it.
  Cells in which the BGK continuity correction shifts a threshold by more than 30% of the hysteresis
  band are reported as `NA` and excluded from the tables and from Fig. 1. Affected files:
  `m3_sesgo.R`, `m3_Bphi.R`, `fig_ED.R`, their CSV/console outputs and `figuras/fig_ED.png`.
  All other scripts and results are unchanged.
* **v1** (git tag `v1`): code of the first version of the manuscript.

## Requirements

* R ≥ 4.3 (tested with R 4.3.3 on Ubuntu 24.04). **Base R only**: no packages are needed.
* Every script ends with `sessionInfo()`; the saved console outputs are the `*_salida.txt` files.
* Random seeds are fixed inside the scripts (`set.seed`), so a run reproduces the saved CSV files byte for byte
  (checked on 2026-12-08 in a clean session).

## Layout

```
codigo_R/            scripts (.R), saved results (.csv, .rds) and console outputs (*_salida.txt)
codigo_R/sims_jakes/ long Jakes simulations (outage durations) used by Section 7 and the supplement
figuras/             figures of the paper, as produced by the scripts
```

Run every script from inside `codigo_R/` (two scripts write to `../figuras/`):

```
cd codigo_R
Rscript outage_histeresis.R
```

## What reproduces what

| Paper item | Script | Output | Run time* |
|---|---|---|---|
| Sec. IV, numerical verification of E[D], E[U] and the Laplace transform; Euler–Maruyama, exact OU and exact CIR Monte Carlo with BGK correction | `outage_histeresis.R` | `outage_histeresis_mc.csv` | 1 min |
| Table I (OU/Jakes ratio of E[D]) and Jakes simulations | `jakes_comparacion.R` | `jakes_comparacion_ED.csv`, `jakes_comparacion_sim.csv` | 3 min |
| κ fitted at 0 dB (Sec. VI) | `kappa_fit.R` | console | < 1 s |
| (M3) with discrete-monitoring (BGK) correction, B_φ = f_D; OU control | `m3_sesgo.R` | `m3_sesgo.csv`, `m3_sesgo_final.csv` | a few min |
| Table II (M3 sensitivity to B_φ) | `m3_Bphi.R <B_phi> <dt>` (defaults 1, 5e-4); e.g. `Rscript m3_Bphi.R 0.1 2.5e-4` | `m3_Bphi_<B>_<dt>.csv` | 15 s each |
| Fig. 1 (E[D] vs threshold) | `fig_ED.R` (reads the two CSVs above) | `fig_ED.png` (= `figuras/fig_ED.png`) | < 1 s |
| κ matched at the operating threshold; cross-threshold calibration | `calib_mismo_umbral.R` | `calib_mismo_umbral.csv`, `calib_cruzada.csv` | 10 s |
| Long Jakes simulations and long-tail comparison (`Rscript cola_larga.R 250 150` reproduces `cola_larga.csv`) | `cola_larga.R [reps_P1] [reps_P2] [P] [rho0_dB] [seed]` | `cola_larga.csv`, `sim_D.rds` | 11 min |
| Table III and Fig. 2 (unavailability p_blk(T), survival time) | `seccion7_final.R [folder]` (default `sims_jakes`) | `seccion7_tabla.csv`, `seccion7_cola.csv`, `seccion7_resumen.txt`, `../figuras/aplicacion_bloque.png` | 35 s |
| Supplement Tables S-I (OU interpolation of the sampled AR(1) model) and S-II (fade margin in dB) | `margen_dB.R [folder]` (default `sims_jakes`) | `margen_dB_AR1.csv`, `margen_dB.csv`, `margen_dB_curvas.rds` | 30 s |
| Confidence intervals for Table III and Sec. VII (batch means over consecutive outages, B = 10, 20, 40 batches per run; 95% log-scale CI for the OU/Jakes ratio) | `ic_pblk_batch_means.R sims_jakes seccion7_cola.csv seccion7_tabla.csv` | `ic_pblk_resultados.csv`, `ic_pblk_salida.txt` | 10 s |
| Graphical abstract | `graphical_abstract.R [folder]` (default `sims_jakes`) | `../figuras/graphical_abstract.png` | 20 s |
| Earlier block-outage computation; its functions are reused by `cola_larga.R` | `aplicacion_bloque.R` | `aplicacion_bloque.csv` | 50 s |

\* Single core of a cloud VM.

### Long Jakes simulations (`codigo_R/sims_jakes/`)

The files in `sims_jakes/` are lists of simulated outage durations `D` with the total simulated time `Ttot`
(units 1/f_D). They were produced with `cola_larga.R`; each file is `sim_D.rds` renamed:

| File | Command (from `codigo_R/`) | Content |
|---|---|---|
| `sim_D_m20_11.rds` … `sim_D_m20_14.rds` | `Rscript cola_larga.R 250 0 1 -20 <seed>` with seed 11, 12, 13, 14 | P = 1, ρ0 = −20 dB, 4 × 1.05·10⁶ Doppler periods |
| `sim_D_m10_P1.rds`, `sim_D_m10_P2.rds` | `cola_larga.R` with 250 (P = 1) and 150 (P = 2) replications; the seed of these two runs was not recorded | P = 1 and P = 2, ρ0 = −10 dB |

Each P = 1 run of 250 replications takes about 6.5 min.

Reproducibility check (2026-12-08, clean R 4.3.3 session): `Rscript cola_larga.R 250 0 1 -20 11` regenerates `sim_D_m20_11.rds` exactly, and `Rscript cola_larga.R 250 150` regenerates `cola_larga.csv` byte for byte. For the two −10 dB files, the default-seed run gives E[D] = 0.12458 (P = 1) and 0.09952 (P = 2), against 0.12448 and 0.09888 in the stored files, i.e. agreement within 0.7 and 1.8 Monte Carlo standard errors.

## Units and conventions

f_D = 1 (time in Doppler periods), unit power per path, hysteresis margin 3 dB unless stated otherwise.
Comments in the scripts are in Spanish.

## AI assistance

AI-assisted tools (Claude, Anthropic) were used in preparing and verifying parts of this code; all results were checked by the authors.

## License

MIT (see `LICENSE`).
