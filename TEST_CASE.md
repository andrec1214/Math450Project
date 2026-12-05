# Test case: Ω = 1 vs Ω = 1.2

Initial condition from the PDF: `A(0,T) = a₀[1 + 0.1 cos(ΩT)]`, a₀ = 0.03 m,
solved to X = 100 m (the PDF asks for 20 m; going farther makes the behavior
clear). Figure: [`figures/test_case.png`](figures/test_case.png).

Write the moving-frame NLS as `i A_X + p A_TT + q|A|²A = 0`, with
p = γ₁/c_g³ ≈ −0.102 and q = γ₂/c_g ≈ −65.2.

## The cutoff

A small modulation of frequency Ω grows only if Ω is below

```
Ω_c = √(2 q a₀² / p) ≈ 1.073 s⁻¹
```

Ω = 1 is below it (unstable). Ω = 1.2 is above it (stable).

## Ω = 1.2: stable, periodic every ~96 m

Above the cutoff the modulation oscillates as cos(κX), with

```
κ = |p| Ω √(Ω² − Ω_c²) ≈ 0.0658 m⁻¹
```

| Distance | Prediction | Solver |
|---|---|---|
| π/(2κ) ≈ 23.9 m | modulation flat | flattest at 23.9 m |
| π/κ ≈ 47.8 m | modulation inverted (peaks ↔ dips) | most inverted at 47.8 m |
| 3π/(2κ) ≈ 71.6 m | flat again | flattest at 71.8 m |
| 2π/κ ≈ 95.5 m | back to the starting shape | returns at 95.7 m |

The full period is about 96 m. The peak-amplitude curve repeats every ~48 m,
because the largest |A| is the same whether the modulation is upright or
inverted. The peak never rises above its starting 0.033 m.

## Ω = 1: unstable, grows then saturates

Below the cutoff the modulation grows at rate

```
σ = |p| Ω √(Ω_c² − Ω²) ≈ 0.0396 m⁻¹
```

so the peak should follow roughly `a₀ + 0.1 a₀ cosh(σX)` while the modulation
is still small:

| X | Linear prediction | Solver |
|---|---|---|
| 20 m | 0.0340 m | 0.0340 m |
| 50 m | 0.0411 m | 0.0410 m |
| 100 m | 0.109 m | 0.046 m |

Linear theory holds up to ~50 m. After that the nonlinear term stops the
growth: the peak tops out at **0.052 m at X ≈ 81 m**, then starts back down.
This is the known NLS behavior called Fermi–Pasta–Ulam(–Tsingou) recurrence:
an unstable modulation grows, peaks, and returns toward its starting shape
over a longer distance (more than 100 m here).

## Answer to the PDF's question

Yes, there is a major difference. Ω = 1 is below the instability cutoff
Ω_c ≈ 1.07 s⁻¹, so its modulation grows (about 30% by the PDF's 20 m, peaking
near 0.052 m at ~81 m). Ω = 1.2 is above the cutoff, so its modulation only
oscillates and returns to its starting shape every ~96 m. In both cases E is
conserved to rounding error (< 1e-14).
