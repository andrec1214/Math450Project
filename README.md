# MATH 450 Final Project: NLS Wave Envelope

Numerical solution of the nonlinear Schrödinger (NLS) equation for the wave
envelope A(X, T), compared with wave tank measurements. The assignment is in
[NLS.pdf](NLS.pdf); the data description is in the screenshot of the
instructor's post.

## Files

| File | What it is |
|---|---|
| `envelope.m` | Loads probe data, plots the waterfall, extracts the envelope \|A\| at every probe (Hilbert transform and peak/trough average), saves `envelopes_<file>.mat` |
| `nls_solver.m` | Part 1: test case for Omega = 1 and 1.2 s⁻¹. Part 2: solves the NLS from probe 21 and compares with the measured \|A\| at every probe |
| `VA1_001.DAT`, `G1.DAT` | Experimental data (all groups use VA1_001; G1 is Group 2's assigned set, IIG1_001) |
| `figures/` | Output figures (MATLAB R2026b) |
| `TEST_CASE.pdf` | Writeup of the test case results (Ω = 1 vs 1.2); source in `TEST_CASE.tex` |
| `TODO.txt` | Open questions and the extra checks we ran |

## How to run

1. Run `envelope.m` (creates `envelopes_VA1_001.mat`).
2. Run `nls_solver.m`.

For G1: set `fileName = 'G1.DAT'` in the first script and
`dataset = 'G1'` in the solver.

`uniformSpacing = true` in the solver puts every probe 1.2 m apart (no gap at
probe 10). The data favours this (see `TODO.txt`); waiting on the professor.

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
- **Experiment** (means over probes 2–20):

  | | VA1_001 | G1 |
  |---|---|---|
  | Relative RMS error | 0.50 | 0.54 |
  | Same, after removing the time lag | 0.21 | 0.43 |
  | Shape correlation | 0.94 | 0.59 |
  | Peak height ratio (NLS / measured) | 1.05 | 1.01 |
  | E drift in the solver | 1e-6 | 5e-6 |

  VA1 (a regular modulated wave) matches well; G1 (broader, more irregular)
  less so, as expected for a narrow-band model. Most of the remaining error is
  a growing time lag: measured envelopes travel 6–9% faster than deep-water
  c_g. See `TODO.txt`.

## Figures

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
