# MATH 450 Final Project: NLS Wave Envelope

Numerical solution of the nonlinear Schrödinger (NLS) equation for the wave
envelope A(X, T), compared with wave tank measurements. The assignment is in
[NLS.pdf](NLS.pdf); the data description is in [the instructor's post](Screenshot_20261201_213650.png).

## Start here

[Read the experimental analysis](results/README.md) or open a figure directly.

| Dataset | Moving-frame envelopes | Energy and spectrum | Timing validation | Tables |
|---|---|---|---|---|
| VA1 | [Probes 9 and 1](figures/VA1/VA1_nls_vs_measured.png) | [Analysis](figures/VA1/VA1_analysis.png) | [Timing](figures/VA1/VA1_timing.png) | [CSVs](results/VA1_001/) |
| G1 | [Probes 9 and 1](figures/G1/G1_nls_vs_measured.png) | [Analysis](figures/G1/G1_analysis.png) | [Timing](figures/G1/G1_timing.png) | [CSVs](results/G1/) |

See the input bins carrying 90% of the power for [VA1](figures/VA1/VA1_mode_counts.png) and [G1](figures/G1/G1_mode_counts.png).
See the downstream two-sided Fourier modes for [VA1](figures/VA1/VA1_modes.png) and [G1](figures/G1/G1_modes.png).

The envelope figures use the timing correction estimated from probes 20–11.
The NLS equation and physical probe positions are unchanged.

The [test case writeup](TEST_CASE.pdf) covers the prescribed modulations.
Running `nls_solver` exports the linear and nonlinear Fourier modes for
[Ω = 1 rad/s](figures/test_case_fourier_modes.png) and
[Ω = 1.2 rad/s](figures/test_case_fourier_modes_1.2.png). The dotted line marks the assigned 20 m distance. The graph
uses |FFT(A)|/N for the complex field. Each sideband curve gives the magnitude
of **one** member of the symmetric pair. For Ω = 1, at 20 m each first sideband reaches
2.06 mm in the NLS solution and stays at 1.50 mm in the linear solution.
The NLS sidebands peak near 81 m, then decrease as the carrier recovers.
For Ω = 1.2 each nonlinear first sideband oscillates between 0.67 and 1.50 mm
over 100 m and measures 0.75 mm at 20 m.
The script checks the analytical amplitudes, sideband symmetry and conservation
of the sum of squared magnitudes across all Fourier modes.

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
the CSVs and experimental figures for both datasets. No MAT files or edits are needed.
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
- **Experiment**. With a timing fit from probes 20–11, the mean relative RMS
  error across probes 9–1 is 49.69% for VA1 and 55.25% for G1.
  See [validation](results/README.md) for details and limitations.

## Figures

The batch script updates the envelope, timing, energy/spectrum, signed Fourier modes and waterfall
plots in [VA1](figures/VA1/) and [G1](figures/G1/). Each waterfall uses one
shared axis with vertical offsets. The zoomed [VA1](figures/VA1/VA1_probe21_envelope_zoom.png)
and [G1](figures/G1/G1_probe21_envelope_zoom.png) plots show both envelope
estimates at probe 21. The moving-frame and numerical conservation plots
support the experimental analysis. The [test case plots](figures/)
remain at their original paths for LaTeX. Earlier layouts and exploratory
depth and spacing plots are available in Git commit `82598a5`.
