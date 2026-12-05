# MATH 450 Final Project: NLS Wave Envelope (VA1)

Solves the moving-frame NLS equation from [NLS.pdf](NLS.pdf) and compares it
with the VA1 wave tank data.

## Run (MATLAB)

1. `envelope.m`: loads `VA1_001.DAT` (probe 10 removed), plots the waterfall,
   and builds the envelope at every probe from the crests and troughs,
   A = (A⁺ − A⁻)/2. Saves `envelope_VA1.mat`.
2. `nls_solver.m`: central differences for A_TT (periodic in T), RK4 in X.
   Starts from the probe 21 envelope and compares the NLS with the measured
   envelope at every probe.

## Figures

| File | Shows |
|---|---|
| `VA1_waterfall.png` | All probes stacked over time |
| `VA1_probe21_envelope.png` | Probe 21 data, its crests and troughs, and the envelope |
| `VA1_nls_vs_measured.png` | NLS vs measured \|A\| at probes 21, 16, 11, 5, 1 |
| `VA1_E_conservation.png` | Relative change in E during the VA1 run |

## Results

- VA1: the NLS follows the measured envelope closely near the wavemaker and
  drifts further from it with distance, mostly because the measured wave groups
  arrive earlier than the NLS predicts. E conserved to ~2e-7.
