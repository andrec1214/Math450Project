# Wave tank results

Run `analyze_experiments` in MATLAB from the repository root to regenerate
twelve figures and seven CSV files. These results use MATLAB R2026b.

## Where to start

The envelope plots show the first and last downstream validation stations.
The timing plots show the fitted lag and the error across separate windows.
The energy and spectrum plots use the nominal moving frame and the probe 21
elevation record, respectively.

| Dataset | Figures | Tables |
|---|---|---|
| VA1 | [Envelopes](../figures/VA1/VA1_nls_vs_measured.png) · [Timing](../figures/VA1/VA1_timing.png) · [Energy and spectrum](../figures/VA1/VA1_analysis.png) | [Models](VA1_001/VA1_001_models.csv) · [Probes](VA1_001/VA1_001_probes.csv) · [Windows](VA1_001/VA1_001_windows.csv) |
| G1 | [Envelopes](../figures/G1/G1_nls_vs_measured.png) · [Timing](../figures/G1/G1_timing.png) · [Energy and spectrum](../figures/G1/G1_analysis.png) | [Models](G1/G1_models.csv) · [Probes](G1/G1_probes.csv) · [Windows](G1/G1_windows.csv) |

## How many modes carry most of the input power?

[VA1 input power](../figures/VA1/VA1_mode_counts.png) · [G1 input power](../figures/G1/G1_mode_counts.png)

Each bar represents one 0.01 Hz bin. Blue bars mark the strongest bins, added
until their combined power reaches at least 90% of the band total. The horizontal
axis shows offsets from 1 Hz, so −0.1 Hz corresponds to 0.9 Hz. Both windows
share a vertical scale within each dataset.

At probe 21, the [fewest frequency bins accounting for 90% of the power](mode_counts.csv)
in the 0.5–1.5 Hz band were as follows.

| Input interval | VA1 | G1 |
|---|---:|---:|
| 50–150 s | 5 | 29 |
| 150–250 s | 5 | 30 |

Both records use 100 s intervals, a periodic Hann window and 0.01 Hz spacing.
We rank squared Fourier magnitudes and count only the positive band because
the real signal has a mirror copy at negative frequencies. A single physical
wave can contribute to several bins. G1 spreads power over many more bins,
which may help explain why a narrow-band NLS approximation captures its
envelope less accurately. This count cannot identify sensor noise or establish
the cause of the prediction error.

## Reading the two-sided Fourier plots

The probe 21 plots show the real elevation spectrum around ±1 Hz. Each
coefficient uses |FFT|/N. The two halves mirror each other because the record
is real. Each peak has half the amplitude of the corresponding one-sided peak.

The [VA1](../figures/VA1/VA1_modes.png) and [G1](../figures/G1/G1_modes.png)
plots show signed offsets from the carrier at probes 9 and 1. Zero means
1 Hz. Offsets of −0.1 and +0.1 Hz mean 0.9 and 1.1 Hz. We demodulate the
analytic elevation at 1 Hz and conjugate the numerical field to match its
positive temporal frequency convention. We transform the complex envelopes
before taking magnitudes. Both use nominal moving-frame times, a periodic
Hann window and normalization by the sum of the window weights.

The solver still starts with zero modulation phase. The measured envelope
retains phase, so differences in sideband heights can reflect initialization.
In VA1 at probe 1 the measured −0.1 Hz sideband is stronger than the +0.1 Hz
sideband. These magnitudes alone cannot identify dispersion or travel direction.

## What the model predicts

The numerical solution advances in space from probe 21 at X = 0. The plotted
moving-frame clock starts at zero, so T = t − t_start − X/c_g. All calculations
use the assigned deep-water coefficients and the original probe positions.
The initial condition is the smoothed Hilbert magnitude with zero initial phase.
The linear comparison sets q = 0. Transport simply carries that initial envelope
at c_g without dispersion or nonlinearity.

For each probe, divide the RMS difference in envelope magnitude by the RMS
measured magnitude over the same samples. Average the ratios with equal weight
over the 19 downstream stations. Probe 21 supplies the input and probe 10 is broken.

The model tables retain unadjusted and independently aligned scores for
reproducibility. The displayed envelopes use one upstream fit for both
validation stations. The input spectrum for VA1 has a distinct 1 Hz peak
and sidebands at 0.9 and 1.1 Hz. G1 has several comparable peaks near 1 Hz.

Alignment fits each model at each probe separately by minimizing squared
differences over shifts from −6 to +6 s in 0.02 s steps. These scores describe
shape agreement using the measured arrival times. The linear G1 fit reached the
search limit at one station. Negative lags mean earlier measured arrival.

## Can upstream timing predict downstream timing?

Fit a line through the origin to NLS lags at probes 20–11, then sample the
observations at t_start + T + X/c_g + βX. The nine probes 9–1 play no role
in estimating β. Only those nine probes enter the following scores.

| Record | β (s/m) | With upstream correction |
|---|---:|---:|
| [VA1](VA1_001/VA1_001_probes.csv) | −0.1030 | 49.69% |
| [G1](G1/G1_probes.csv) | −0.1410 | 55.25% |

Timing accounts for part of the downstream disagreement. The correction is a
diagnostic and leaves the PDE unchanged. Residuals jump across the missing
station. A separate comparison of successive measured envelopes over 50–150 s
(search range 0–4 s) gives delays of 1.52 s and 1.50 s from probe 11 to 9.
These resemble adjacent-station delays. We retain the nominal 2.4 m gap because
the delays alone cannot establish physical positions or tank depth.

## Sensitivity to record selection

The first row of each windows CSV is the original comparison. Subsequent rows
use separate windows starting every 80 s from 50 s. Each end is chosen within
75 ± 5 s of its start using only probe 21. The statistics below exclude the
original overlapping comparison.

Each separate window uses its own upstream fit. Mean corrected errors across
probes 9–1 are 50.50% for the two VA1 windows and 62.19% for the six G1 windows.

G1 varies appreciably with the record. Two windows provide only a limited
check for VA1. The solver normally minimizes endpoint amplitude mismatch.
A second test also penalizes slope mismatch, weighting both squared differences
by their respective inverse variances. Scoring both choices on identical
samples from 5 to 65 s after each start changes the mean error by at most
0.14 percentage points. The original endpoint rule remains the default.

## Conservation and figures

In the original runs, the maximum relative drift of the numerical integral
E = ΔT Σ |A|² over all spatial steps was 9.69 × 10⁻⁷ for VA1 and 5.05 × 10⁻⁶
for G1. The measured integral at probe 1 was 78.95% and 87.68% of the
probe 21 value, respectively. It varied nonmonotonically. Arrival times,
finite windows and sensor differences can affect these measurements, so this
comparison alone cannot identify dissipation.

CSV errors and drifts are fractions. The probe tables include the input station
for reference. Its previous-station delay is undefined. The original window has
no slope-matching trial. These fields are recorded as NaN.
