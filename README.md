# MATH 450 — Wave envelope evolution in a moving frame

[Experimental results](results/README.md)

Samuel Roberto, David Huang, and Andre Luiz Cardoso · Group 2 · Fall 2026

We solved the nonlinear Schrödinger equation (NLS) in a moving frame and
compared the predicted envelope magnitude with wave tank measurements.
We studied numerical verification, Benjamin–Feir instability,
Fourier modes, and both experiments.

## Main findings

- **Prescribed test cases.** Both envelopes started with a 33.0 mm peak.
  At 20 m the peak reached 34.0 mm for Ω = 1 rad/s and fell to 30.9 mm for
  Ω = 1.2 rad/s. The two frequencies straddle the predicted instability
  threshold of 1.073 rad/s. The supplementary 100 m runs show how energy
  shifts between the carrier and sidebands.
- **Tank predictions.** At the prescribed arrival times, linear propagation
  gave the lowest mean relative RMS error across 19 downstream probes in
  both experiments. After fitting a separate lag at each probe, NLS gave
  the best shape agreement for VA1, while the linear model still led for G1.
- **Input spectra.** Five frequency bins accounted for at least 90% of VA1's
  power in the 0.5–1.5 Hz band. G1 required 29 and 30 bins in two 100 s
  windows. This measures how concentrated the signal is. It cannot identify
  measurement noise.

## Figures and data

| Experiment | Envelopes | Timing | Energy and spectrum | Input power | Fourier modes | Tables |
|---|---|---|---|---|---|---|
| VA1 | [Probes 9 and 1](figures/VA1/VA1_nls_vs_measured.png) | [Validation](figures/VA1/VA1_timing.png) | [Overview](figures/VA1/VA1_analysis.png) | [Bins](figures/VA1/VA1_mode_counts.png) | [Sidebands](figures/VA1/VA1_modes.png) | [CSVs](results/VA1_001/) |
| G1 | [Probes 9 and 1](figures/G1/G1_nls_vs_measured.png) | [Validation](figures/G1/G1_timing.png) | [Overview](figures/G1/G1_analysis.png) | [Bins](figures/G1/G1_mode_counts.png) | [Sidebands](figures/G1/G1_modes.png) | [CSVs](results/G1/) |

The envelope plots use a single timing slope per experiment fitted at
probes 20–11. Across the nine held-out probes 9–1, the corrected NLS errors
were 49.69% for VA1 and 55.25% for G1. This fit changes the observation
times and leaves the simulated field unchanged. The [results guide](results/README.md)
explains how this test differs from local alignment and gives the
[Fourier bin counts](results/mode_counts.csv).

The theoretical figures show the [exact linear benchmark](figures/test_case_linear_check.png),
[peak amplitude and conservation](figures/test_case_peak_E.png),
[envelope profiles](figures/test_case_A_vs_T.png), and Fourier modes for
[Ω = 1](figures/test_case_fourier_modes.png) and
[Ω = 1.2](figures/test_case_fourier_modes_1.2.png). Each sideband curve
shows the magnitude of one member of the symmetric pair.

## Reproduce the analysis

Run these commands from the repository root in Matlab.

```matlab
analyze_experiments
envelope
nls_solver
```

- `analyze_experiments` reads both DAT files directly and regenerates
  12 experimental figures and seven CSV files. It can run on its own.
- `envelope` displays the probe records and compares the smoothed Hilbert
  magnitude with the crest/trough estimate. It saves `envelopes_VA1_001.mat`
  for the interactive solver.
- `nls_solver` runs both theoretical cases, exports the two Fourier-mode
  figures, and displays the tank comparison. For an interactive G1 run,
  set `fileName = 'G1.DAT'` in `envelope.m` and `dataset = 'G1'` in
  `nls_solver.m`, then rerun those two scripts.

The solver advances in distance X using RK4 and centered differences in
periodic moving-frame time T. Probe 21 supplies the initial magnitude with
zero modulation phase. The reported runs omit broken probe 10 and retain
the nominal 2.4 m gap between probes 11 and 9. Leave `uniformSpacing = false`
to reproduce that geometry.

## Project references

- [Assignment](NLS.pdf) and [instructor's data description](Screenshot_20261201_213650.png)
- [VA1_001.DAT](VA1_001.DAT), the common experiment, and [G1.DAT](G1.DAT), Group 2's IIG1_001 record
- [Standalone test-case writeup](TEST_CASE.pdf) and [source](TEST_CASE.tex)
- [Preprocessing](loadWaves.m), [coefficients](waveCoefficients.m), [RK4 solver](solveNLS.m), and [comparison methods](compareWaves.m)
- [Historical checks](TODO.txt). Original standalone solvers are in Git commit
  `493098b`. Earlier layouts and exploratory depth and spacing plots are in `82598a5`.
