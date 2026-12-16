# Wave tank results

Run `analyze_experiments` from the project root in MATLAB to regenerate both
figures and six CSV files. These results use MATLAB R2026b.

## Where to start

The overview shows unadjusted errors, timing, conservation and the probe 21
spectrum. The validation figure compares downstream errors and overlays the
measured and simulated envelopes at probes 9 and 1. Its right panel uses a
separate upstream fit for each window.

| Dataset | Overview | Timing validation | Tables |
|---|---|---|---|
| VA1_001 | [Overview](VA1_001/VA1_001_analysis.png) | [Validation](VA1_001/VA1_001_validation.png) | [Models](VA1_001/VA1_001_models.csv) · [Probes](VA1_001/VA1_001_probes.csv) · [Windows](VA1_001/VA1_001_windows.csv) |
| G1 | [Overview](G1/G1_analysis.png) | [Validation](G1/G1_validation.png) | [Models](G1/G1_models.csv) · [Probes](G1/G1_probes.csv) · [Windows](G1/G1_windows.csv) |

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

| Record at probe 21 | NLS | Linear | Transport | Aligned NLS | Aligned linear | Aligned transport |
|---|---:|---:|---:|---:|---:|---:|
| [VA1, 50–150.2 s](VA1_001/VA1_001_models.csv) | 49.51% | 39.19% | 42.66% | 21.39% | 32.93% | 26.74% |
| [G1, 50–145.9 s](G1/G1_models.csv) | 54.40% | 43.46% | 48.67% | 41.34% | 35.87% | 37.97% |

Linear propagation has the lowest raw error in both records. After alignment,
NLS reproduces VA1 best and linear propagation still leads for G1. VA1 has a
distinct 1 Hz peak and sidebands at 0.9 and 1.1 Hz. G1 has several comparable
peaks near 1 Hz. The spectra alone cannot establish why the models differ.

Alignment fits each model at each probe separately by minimizing squared
differences over shifts from −6 to +6 s in 0.02 s steps. These scores describe
shape agreement using the measured arrival times. The linear G1 fit reached the
search limit at one station. Negative lags mean earlier measured arrival.

## Can upstream timing predict downstream timing?

Fit a line through the origin to NLS lags at probes 20–11, then sample the
observations at t_start + T + X/c_g + βX. The nine probes 9–1 play no role
in estimating β. Only those nine probes enter the following scores.

| Record | β (s/m) | Original NLS | With upstream correction |
|---|---:|---:|---:|
| [VA1](VA1_001/VA1_001_probes.csv) | −0.1030 | 76.48% | 49.69% |
| [G1](G1/G1_probes.csv) | −0.1410 | 71.27% | 55.25% |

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
original overlapping comparison. Spread is the sample standard deviation.

| Record | Windows | Mean NLS error ± spread | Range | Mean linear error |
|---|---:|---:|---:|---:|
| [VA1](VA1_001/VA1_001_windows.csv) | 2 | 48.74% ± 1.28 pp | 47.84–49.64% | 39.11% |
| [G1](G1/G1_windows.csv) | 6 | 58.09% ± 7.80 pp | 49.36–68.24% | 47.43% |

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

![VA1 errors, lag, envelope integral and elevation spectrum](VA1_001/VA1_001_analysis.png)

![G1 errors, lag, envelope integral and elevation spectrum](G1/G1_analysis.png)

CSV errors and drifts are fractions. The probe tables include the input station
for reference. Its previous-station delay is undefined. The original window has
no slope-matching trial. These fields are recorded as NaN.
