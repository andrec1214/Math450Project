# MATH 450 Final Project: NLS Wave Envelope

Numerical solution of the nonlinear Schrödinger (NLS) equation for the wave
envelope A(X, T), compared with wave tank measurements. The assignment is in
[NLS.pdf](NLS.pdf); the data description is in [the instructor's post](Screenshot_20261201_213650.png).

## Start here

[Read the experimental analysis](results/README.md) or open a figure directly.

| Dataset | Error, lag, energy and spectrum | Downstream timing validation | CSV tables |
|---|---|---|---|
| VA1 | [Overview](results/VA1_001/VA1_001_analysis.png) | [Validation](results/VA1_001/VA1_001_validation.png) | [VA1 folder](results/VA1_001/) |
| G1 | [Overview](results/G1/G1_analysis.png) | [Validation](results/G1/G1_validation.png) | [G1 folder](results/G1/) |

The [test case writeup](TEST_CASE.pdf) covers the prescribed modulations.
The original standalone scripts are in Git commit `493098b`. Use
`git show 493098b:nls_solver.m` or `git show 493098b:envelope.m` to read them
without changing the current files.

## Files

| File | What it is |
|---|---|
| `analyze_experiments.m` | Runs both datasets directly from the DAT files and exports the [results](results/) |
| `loadWaves.m`, `waveCoefficients.m` | Shared preprocessing and prescribed deep-water coefficients |
| `compareWaves.m`, `solveNLS.m` | Moving-frame comparisons and the periodic RK4 solver |
| `envelope.m` | Loads probe data, plots the waterfall, extracts the envelope \|A\| at every probe (Hilbert transform and peak/trough average), saves `envelopes_<file>.mat` |
| `nls_solver.m` | Part 1: test case for Omega = 1 and 1.2 s⁻¹. Part 2: solves the NLS from probe 21 and compares with the measured \|A\| at every probe |
| `VA1_001.DAT`, `G1.DAT` | Experimental data (all groups use VA1_001; G1 is Group 2's assigned set, IIG1_001) |
| `figures/` | Output figures (MATLAB R2026b) |
| `TEST_CASE.pdf` | Writeup of the test case results (Ω = 1 vs 1.2); source in `TEST_CASE.tex` |
| `TODO.txt` | Historical investigation notes |

## How to run

Run **`analyze_experiments`** in MATLAB from the repository root to regenerate
the CSVs and summary figures for both datasets. No MAT files or edits are needed.
See the [analysis and validation results](results/README.md).

For the interactive figures and theoretical test case follow these steps.

1. Run `envelope.m` (creates `envelopes_VA1_001.mat`).
2. Run `nls_solver.m`.

For G1: set `fileName = 'G1.DAT'` in the first script and
`dataset = 'G1'` in the solver.

`uniformSpacing = true` in the solver puts every probe 1.2 m apart (no gap at
probe 10). This is an optional sensitivity test. The reported analysis keeps the 2.4 m gap.

## Method

- **Envelope:** Hilbert transform \|η + iH[η]\|, smoothed over one wave period,
  cross-checked against the peak/trough average (A⁺ − A⁻)/2. The two agree.
- **NLS:** moving-frame equation `i A_X + (γ₁/c_g³) A_TT + (γ₂/c_g)|A|²A = 0`,
  central differences in T with periodic boundaries, RK4 in X at half the
  stability limit.
- **Probes:** 1.2 m apart, probe 10 removed (broken).

## Results

- **Test case:** instability cutoff Omega_c ≈ 1.073 s⁻¹. Omega = 1 is unstable:
  the peak grows from 0.033 to 0.034 m by X = 20 m and to 0.052 m by ~80 m,
  then starts to come back down. Omega = 1.2 is stable: the modulation only
  oscillates (it flips and returns to its starting shape by ~100 m). Run to
  100 m so the difference is visible; the PDF's 20 m range is marked.
  E is conserved to ~1e-14.
- **Experiment**. Mean relative RMS errors across probes 20 through 1, excluding 10.
  Each aligned score uses a separate fitted lag per model and probe.

  | Dataset | NLS | Linear | Transport | Aligned NLS | Aligned linear | Aligned transport |
  |---|---:|---:|---:|---:|---:|---:|
  | VA1 | 49.51% | 39.19% | 42.66% | 21.39% | 32.93% | 26.74% |
  | G1 | 54.40% | 43.46% | 48.67% | 41.34% | 35.87% | 37.97% |

  Linear propagation has the smallest unadjusted error in both records.
  NLS best reproduces the aligned VA1 envelope. A separate upstream timing
  fit reduces downstream error in both experiments. See [validation](results/README.md)
  for the probe split, window sensitivity and limitations.

## Earlier figures

The original plots are grouped under [VA1](figures/VA1/) and [G1](figures/G1/).
[Exploratory figures](figures/exploratory/) cover uniform spacing and finite
depth. The three [test case plots](figures/) remain at their original paths
for the LaTeX source. The batch analysis writes all new outputs to `results/`.

| Figure | Shows |
|---|---|
| `<data>_waterfall.png` | Stacked time series of all probes |
| `<data>_probe21_envelope.png` | Probe 21 signal with both envelopes (initial condition) |
| `<data>_nls_vs_measured.png` | NLS, linear (q = 0) and measured \|A\| at probes 21, 16, 11, 5, 1, in the moving frame T = t − x/c_g |
| `<data>_nls_vs_measured_uniform.png` | Same, with uniform 1.2 m probe spacing |
| `<data>_nls_vs_measured_shifted.png` | Same, with each probe's data shifted by its best-fit lag (shape-only comparison; the lag is fitted) |
| `<data>_moving_frame.png` | Measured envelopes vs lab time t and vs moving-frame T, showing what the frame shift does |
| `test_depth_0.6m.png` | Reference only (not made by the scripts): VA1, NLS vs measured with h = 0.6 m (finite-depth c_g and p, deep-water q) and uniform 1.2 m spacing. No fitting |
| `test_depth_lag.png` | Reference only (not made by the scripts): lag of the data vs X for deep water and h = 1.0, 0.7, 0.6, 0.5, 0.4 m, both probe spacings. Finite-depth c_g and p, deep-water q. Lag is flat at h ≈ 0.6 m (VA1) and 0.5 m (G1) with uniform spacing |
| `<data>_E_conservation.png` | Relative change in E during the experimental run |
| `test_case_peak_E.png` | Test case (Benjamin–Feir instability): peak amplitude vs X and relative change in E for Ω = 1 and 1.2 |
| `test_case_A_vs_T.png` | Test case: \|A\| vs T at X = 0, 20, 50, 100 m for Ω = 1 and 1.2 |
| `test_case_linear_check.png` | Linear check (q = 0): numerical vs exact solution, and the error vs X |
