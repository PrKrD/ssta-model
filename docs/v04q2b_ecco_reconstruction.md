# V04-Q2b — Regional native ECCO anomaly reconstruction
27 December 2026 · offline · North Atlantic, 48–56°N, 45–30°W

The native ledger closes for all **60 months × 3 cuts**. The principal
scientific caveat is not roundoff: spatial averaging and the depth cut
change how large opposing process increments appear. This is a five-year,
model-assisted benchmark, not independent observations. No production
response comparison, model integration, H1–H3 selection or Q3 execution.

## Evidence and reproduction

Use [P](v04p_ecco_feasibility.md), the [Q1 preregistration](v04q1_ecco_experimental_design.md)
and [Q2a](v04q2a_ecco_acquisition.md). The offline audit pins the SHA-256
of the inventory and complete receipt, reconciles each name, revision, size,
SHA-512 and SHA-256, and rechecks the NetCDF schema, coordinates and dates
against P. Geometry has no published SHA-512; use P's SHA-256 plus the
retained receipt. No remote revision check or credential access. P's
reference hashes include the original H, E3 and February B0 pair; the latter
were hash checks only. The original science inputs are checked again after
rendering. Do not use the network-enabled Q2a CLI to reproduce Q2b.

From the repository root with the project environment and visualization
extra, use a **new** run directory:

```sh
PYTHONPATH=src .venv/bin/python experiments/run_v04q2b.py --out runs/scientific_analysis/v04q2b/reproduction
```

[Runner](../experiments/run_v04q2b.py) · [native ledger](../src/ssta_model/analysis/ecco_reconstruction.py)
· [statistics](../src/ssta_model/analysis/ecco_statistics.py) ·
[rendering](../experiments/plot_v04q2b.py) · [tests](../tests/test_ecco_reconstruction.py).
The [final run](../runs/scientific_analysis/v04q2b/final/) alone is
authoritative. The parent contains the initial technical run; its
`accepted/` subdirectory is an intermediate face-partition check, not
the final analysis. Retain these separately; no historical ledger rewritten.

## Native control volume and gates

195/195 wet centres qualify, area 889,752,902,400 m². H spans 82.41–513.96 m
(area mean 200.65 m). P's 16×16 spherical quadrature uses the original
bilinear winter field, full E3 coverage and a cut above the bottom.
No mask changes. Reference volume weights are fixed within each cut.
Monthly mean THETA uses reference wet thickness, not endpoint storage.

At each boundary s=1+ETAN/Depth, d=drF hFacC, h=Σ f d s,
C=1029×3994 Σ f d s THETA and T=C/(1029×3994 h). Reference fractions
f are clipped linear interface fractions, or whole cells ending above /
starting above H. All budget arithmetic is float64. Per unit area,
horizontal convergence is west−east+south−north and vertical convergence
is upward lower−upper. Native ADV and DF are already face-integrated;
scaled volume velocities take dyG drF, dxG drF and rA once. A shared
face cancels on min(f₁,f₂); the excess on the deeper side is the exposed
step. External, step and top terms are retained, not new sources.
All 13 rotated tile 10/2 pairs cancel with opposite signs at every level;
shared interior heat and volume sums checked separately. Lower advection
excludes the top, while the vertical ledger includes it. Surface deposition
uses P's two-exponential shortwave profile and truncation, plus TFLUX
minus oceQsw at the top. No double-counting of mass heat, surface volume
or radiation; oceFWflx remains unavailable.

The independent residuals are ΔC/τ minus the seven physical heat rates
and Δh/τ minus lateral and vertical volume convergence, **before** adding
any remainder. First-month checks precede March: all eight P area terms
per cut agree to 1e−9 W/m² absolute, both RMS residuals to reported
precision, represented volume and mean THETA reproduce P (fractional
7.443109 °C; heat 4.72297e−5 W/m² and volume 2.45394e−12 m/s RMS).
The 61 unique UTC boundaries include both leap Februaries; successive
end/start arrays agree exactly.

| Cut | Maximum monthly heat RMS (W/m²) | Maximum monthly volume RMS (m/s) | Regional variance (K²) | Local variance (K²) |
|---|---:|---:|---:|---:|
| Fractional | 7.524e−5 | 3.093e−12 | 0.102968 | 0.171836 |
| Shallower | 7.373e−5 | 2.965e−12 | 0.109764 | 0.181092 |
| Deeper | 7.739e−5 | 3.372e−12 | 0.095564 | 0.163642 |

Heat maxima occur September 2009; volume maxima December 2010 for
fractional/shallow and May 2010 for deep. Largest individual absolute
residuals 3.559e−4 W/m² and 2.251e−11 m/s. No monthly failure against
0.001 W/m² and 1e−10 m/s; no exclusions or tolerance changes.

**Geometry is not closure.** P fixes the base at datum −H, so the endpoint
reference-coordinate limit is (H+ETAN)/s. This reproduces February's
+2.4916 W/m² adjustment. Over 60 months the signed regional adjustment
averages +0.0256 W/m², regional RMS 1.5465 W/m² (absolute storage RMS
142.13 W/m²), local space–time RMS 1.7552 W/m² and peak regional magnitude
3.681 W/m². Neither this nor a moving-surface depth sensitivity supplies
the missing time-integrated flux through a geometric cut.

## Anomalies and work

For X=C,h,T use the mean of completed endpoints in each calendar month
as b, including cyclic use of February's b at initialization. For monthly
THETA average by forcing month. Form raw increments I from actual Gregorian
seconds τ times each heat or volume rate, including the independent remainder.
For temperature divide heat increments by ρcp h_mid and add
−T_mid Δh/h_mid, from the exact midpoint product rule. For each forcing
month subtract F=τΣI/Στ from each process (alternative F=mean I).
Add a distinct calendar increment ΣF−Δb. Thus ΣJ=Δ(X−b), including the
first February whose starting sample differs from the completed endpoints.
No independent trend removal. First-year omission refits on 48 intact
intervals. Equal-month centering changes the allocation, not the state.

For x=T−b and each process including corrections, work is x_mid J_i.
Sum to Δ(x²/2), also after subtracting the same sample mean at both ends.
Check mean work against **mean(x_start J_i) + mean(J_i²)/2 +
Σ_{j≠i} mean(J_i J_j)/2**. These are uncentred products, not covariances.
Use population-centred matrices separately; row sums give Cov(J_i,Δx),
grand sum Var(Δx). Report positive/negative parts averaged over *all*
intervals, zeros included. Divide by τ for work rate. The change in
half-square is not the variance level.

## Variability and compensation

The 60 completed endpoints give regional SD 0.32089 K and root mean
local variance 0.41453 K. The regional series is averaged with reference
volume **before** forming statistics; local statistics use area weights
after forming cell moments. Monthly-mean rather than endpoint variance
is 0.09772 and 0.16424 K² respectively. Regional February–January annual
means are −0.0796, −0.3455, +0.3877, −0.1024 and +0.1398 K. Season labels
use the forcing interval; DJF/MAM/JJA/SON regional endpoint variances
are 0.1852/0.0696/0.0610/0.0961 K² versus local
0.2657/0.1229/0.1115/0.1872. Five samples per calendar month; high
winter variance is descriptive, not an independently replicated regime.

| Fractional grouping | Regional RMS increment (K) | Local RMS (K) | Regional mean work (K²) | Local mean work (K²) |
|---|---:|---:|---:|---:|
| Advection | 0.07015 | 0.13020 | +0.002551 | +0.011271 |
| Diffusion | 0.02026 | 0.06659 | −0.003996 | −0.008403 |
| Ocean (sum above) | 0.07279 | 0.12587 | −0.001445 | +0.002867 |
| Surface incl. deposited SW | 0.11671 | 0.15006 | +0.001210 | −0.003027 |
| Moving volume | 0.000308 | 0.000364 | −0.0000069 | −0.0000080 |
| Calendar | 0.003924 | 0.013554 | +0.0000994 | +0.0000253 |
| Heat remainder | 6.54e−9 | 1.64e−7 | +2.50e−10 | +4.95e−10 |

Horizontal and vertical ADV increments covary at −0.011854 K² regionally
and −0.070978 K² locally. Regional horizontal/vertical RMS 0.13765/0.09839 K
therefore exceed their combined RMS. Regional ADV–DF covariance changes
from −0.000193 (shallow) through −0.000017 (fractional) to +0.000070 K²
(deep); the fractional local value is −0.002772 K². Surface–ocean covariance
is instead positive (+0.005824 regional, +0.005517 local K²). Surface
exchange is not an isolated external atmospheric innovation.

For example, regional non-shortwave start covariance is −0.007263 K²,
yet midpoint work is +0.002187 K² after self and cross terms (+0.006929
and +0.002522 K²). Across all processes regional positive and negative
work sum to +0.050695 and −0.050837 K² per interval. Calendar work is
material relative to this small difference; equal-month centering moves
regional calendar RMS to 0.003460 K and work to −0.0000060 K². Do not
attribute the small balance or infer feedback from a sign.

## Dependence and uncertainty

| Lag (months) | Pairs | Regional r | Local mean r | Regional effective N | State leads ocean (K²) | Ocean leads state (K²) |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 59 | 0.8515 | 0.8534 | 10.74 | −0.00717 | +0.00650 |
| 3 | 57 | 0.4876 | 0.5011 | 10.47 | −0.00883 | +0.00393 |
| 6 | 54 | 0.1340 | 0.1892 | 10.02 | −0.00378 | +0.00187 |
| 12 | 48 | −0.5334 | −0.4274 | 8.13 | −0.00038 | −0.00105 |

Use completed x and interval J indexed by the same forcing label, then
shift either series. Q1's truncated autocorrelation-product denominator
through lag 12 is positive on primary support; N capped at pair count.
Shared forcing, persistence and state dependence can all produce lag
asymmetry. Calendar fitting itself constrains same-month correlations.

All 3,125 one-year and 125 two-year circular ordered draws use aligned
February starts, truncating to five years. Identical year multisets reuse
calculations with multiplicity. Refit references, retaining intact
intervals and original lag pairs by origin year; no across-join differences.
Undefined correlations or absent pairs are excluded with valid counts.
Leave-one-out excludes both lag endpoints in the omitted year. Central
95% ranges are descriptive, not confidence guarantees:

* Regional variance 0.0283–0.1371 / 0.0319–0.1462 K² for one-/two-year
  blocks; local 0.0546–0.2018 / 0.0565–0.2032. Dropping year one gives
  0.12061 / 0.18640 K² regional/local. Across five omissions regional
  variance spans 0.0638–0.1206 K².
* One-year regional lag-12 r spans −0.813 to +0.247; surface and ocean
  work ranges both cross zero. The apparent annual reversal is not robust.
  No spectral or decadal claims; reserve comparative interpretation.

## Reusable products and figures

Under the final run, [native.nc](../runs/scientific_analysis/v04q2b/final/native.nc)
retains native indices, lon/lat vertices, areas, H, wet thickness, fractions,
states, fluxes and residuals. Use [fractional_reference_primary.nc](../runs/scientific_analysis/v04q2b/final/fractional_reference_primary.nc)
for calendar fits, anomalies, increments and work. Each cut also has equal
and omit_2008 products. Join on cell and interval start; the next boundary
is the completed endpoint. Use native rates for absolute budgets and the
separate C_flux_prime for heat anomalies. Do not sum derived group totals
or face partitions again. Temperature work is formed before local
aggregation, not by multiplying area means. No common observational mask
has been imposed on these native products.

[Monthly raw ledger](../runs/scientific_analysis/v04q2b/final/monthly.jsonl)
uses cut order fractional, shallow, deep; means there are area means.
[Aggregate ledger](../runs/scientific_analysis/v04q2b/final/statistics.json)
includes statistics for each cut, refit, lag and scale, monthly and
seasonal groupings, full matrices and uncertainty ranges. Statistical
calendar_month keys are forcing months, not endpoint month numbers.
[Inputs](../runs/scientific_analysis/v04q2b/final/inputs.json),
[executed sources](../runs/scientific_analysis/v04q2b/final/sources.json)
and [output seal](../runs/scientific_analysis/v04q2b/final/outputs.json)
are local evidence. Generated products are not in Git.

Vector figures (matching PNG previews alongside):

1. [Native support and winter H](../runs/scientific_analysis/v04q2b/final/01_geometry.pdf)
2. [Monthly closure against gates](../runs/scientific_analysis/v04q2b/final/02_closure.pdf)
3. [Endpoint and mean temperature](../runs/scientific_analysis/v04q2b/final/03_temperature.pdf)
4. [Heat anomaly rates](../runs/scientific_analysis/v04q2b/final/04_heat.pdf)
5. [Seasonal RMS and work](../runs/scientific_analysis/v04q2b/final/05_seasons.pdf)
6. [Compensation](../runs/scientific_analysis/v04q2b/final/06_compensation.pdf)
7. [Covariance and midpoint products](../runs/scientific_analysis/v04q2b/final/07_covariance.pdf)
8. [Vertical representation](../runs/scientific_analysis/v04q2b/final/08_cuts.pdf)
9. [Calendar, volume and residual increments](../runs/scientific_analysis/v04q2b/final/09_corrections.pdf)

## Closeout

Q1's wording “below surface” and P's implementation refer to distinct
geometries. In addition to P's fixed datum, the final run evaluates H/s
in reference coordinates, i.e. H below the instantaneous surface. Its
storage shift relative to fractional is −0.1580 W/m² in February 2008,
0.09624 W/m² regional RMS and 0.11413 W/m² local space–time RMS over
the record. Neither adjustment is a measured closure defect. Fractional
regional RMS of exposed lateral steps alone is 23.98 W/m² for advection
and 5.59 W/m² for diffusion, versus external 62.69 and 5.93 W/m²;
dropping steps would change the control volume.

All shared native fields reproduced exactly across the technical,
face-partition and final runs. No failed month or post-result threshold
change. Maximum scaled errors over cuts, primary/equal and leave-one-out
fits: C 5.27e−15, h 2.40e−15, T 3.67e−15, half-square 3.88e−15,
centred half-square 3.86e−15, work decomposition 3.32e−16 and covariance
sum 3.10e−16. Applied limit 1e−10 times max(1, sum absolute operands).
All 16 focused ECCO tests passed, including local product regression.
Nine rendered figures inspected.

Final run 249.54 s including offline checks and plots (138.48 s native
calculation, 54.53 s statistics); 69.52 MB allocated including products
and ledgers, about 132 MB across Q2b including development evidence,
210.85 GB free at seal. Earlier measured native passes took 116.59 and
187.01 s; these are not included in the final runtime. No science download,
restoration or raw retirement. SHA-256 of outputs.json:
`91894a3c7911552da9b174265faaf69318e975f0561a42436d08e770118815c4`.

**GO — the reconstructed native benchmark is suitable for the preregistered
V04-Q3 comparison.** Preserve the cut, support, timing and correction
sensitivities; the numerical gates do not establish causal attribution
or guarantee a matched observational footprint. Q3 has not begun.
