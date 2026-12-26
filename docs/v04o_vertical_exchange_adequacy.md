# V04-O — Observational adequacy of the vertical exchange closure

**Decision, 26 December 2026:** the implemented pairing is physically
consistent as a discrete fixed-volume closure. The retained observations do
not independently identify its absolute exchange rates. They do show that
zero incoming anomaly is a consequential thermal approximation, not an
observationally neutral baseline. Keep the existing closure and bilinear
depth as the production reference; do not infer a rate correction or approve
a new integration.

## Scope and predeclaration

The study is entirely offline. No model states advanced, production
circulation or H changed, source was fitted, datasets acquired, or bulk
archives restored. V04-N's verified publication and completion receipt and
bound scientific evidence were checked. The base is the original bilinear
fixed winter H. The containing-cell V04-N result is context only.
M03/M04 archive bytes remain offline and unverified now; M01/M02 deliberate
retirements are not missing-required-input waivers.

The [frozen design](../configs/v04o_vertical_exchange_adequacy.toml) and
[local source/predeclaration record](../runs/scientific_analysis/v04o_vertical_exchange_adequacy/predeclaration.json)
specify original H classes (<50, 50–150, ≥150 m), V01-F relaxation thresholds
(3, 7, 30 and 90 days), original area-weighted high-current quantiles and
reference-defined supports. The descriptive material threshold was 10%;
it is not a significance test or an observational error bound. Comparisons
use equal-month reference means and local monthly climatologies. For pooled
thermal moments and the separate day-weighted positive-part diagnostic,
weights use actual calendar month durations. H2 month-start labels and Argo
midpoint labels refer to identical retained interval bounds, not identical
sampling instants. The initial excessively strict timestamp-equality attempt
stopped; its files and trace are retained separately. The successful run
requires equal calendar labels, identical bounds and exact within-source
timestamps, changing no diagnostic or acceptance tolerance.

## Fixed-interface equations and mass/heat verification

In the [Czaja notation](notation.md), the fixed base is the surface
\(z+H(x,y)=0\). Relative to it, upward crossing per horizontal projected area
is \(w_b+\boldsymbol v_b\cdot\nabla H=-S_u\). Vertical velocity alone
is not interface crossing; slope advection contributes even for a fixed base.
Steady volume continuity with no surface-normal flow gives
\(S_u=-\nabla_h\cdot(H\boldsymbol v)=-\nabla_h\cdot(H\boldsymbol v_g+\boldsymbol V_{Ek})\).
Seasonal entrainment would involve a moving interface; this experiment has
no evolving seasonal depth or entrainment diagnosis.

The finite-volume counterpart is \(D_i=\sum_f F_{if}\), mass balance
\(B_{up}-B_{down}=D_i\), with \(B_{up}=\max(D,0)\),
\(B_{down}=\max(-D,0)\), \(S_u=-D/A\) and \(\lambda=B_{up}/V\).
The heat ledger in K m³/s is
\(-\sum_f F_{if}\Theta'_f+B_{up}\Theta'_b-B_{down}\Theta'_i\).
Subtracting and adding the cell tracer gives gradient transport and
\(O=\lambda(\Theta'_b-\Theta'_i)\). Downward export carries the local
tracer and cannot have a second independent loss in gradient form. B0 uses
zero *anomaly* at the incoming base, not zero absolute temperature.
The paired audit reproduced the sealed signed fields exactly, verified
internal/open signed balance and constant-tracer preservation, and recovered
each E3 signed total from V01-F's exact shared-face velocity-divergence × H,
H-remainder and Ekman terms within 10⁻⁷ m³/s. The H-remainder is the discrete
face remainder, not a separately fitted continuum derivative.

## E3 exchange geography

| Original population | North upward / downward (Sv) | South upward / downward (Sv) |
|---|---:|---:|
| All E3 core | 338.99 / 348.26 | 587.45 / 603.41 |
| Deep | 171.77 / 165.46 | 329.72 / 335.81 |
| Relaxation under 7 days | 13.14 / 0.00 | 5.01 / 0.00 |
| Deep and under 7 days | 8.27 / 0.00 | 0.59 / 0.00 |
| Original high-current decile | 127.51 / 113.73 | 210.94 / 190.55 |
| Actual artificial-boundary adjacent | 35.54 / 36.26 | 23.73 / 31.01 |

The 65 under-seven-day E3 cells occupy about **0.036%** of core area but carry
**1.96%** of upward transport. Their incoming-weighted mean native H-gradient
magnitude rises to **191 m/degree north** and **41 south**, compared with **69
and 35** over the respective full cores. Their area-weighted context is
retained separately. In the northern deep rapid subset the H-remainder
contributes roughly **−5.09 × 10⁻⁴ m/s** to incoming-weighted downward-positive
velocity, much more than the velocity-divergence and Ekman terms. The single
southern deep-rapid cell does not establish a population relationship.
Incoming-weighted coast distances of fast-exchange cells are lower than whole
core (163 versus 537 km north; 392 versus 1,283 km south). The native
geostrophic consistency residual is also larger, but can include numerical
representation and source errors. These associations do not identify
artefacts or establish an exchange bias. Not all rapid cells are artificial
boundary cells; an actual open face is a different classification from
proximity to land, and its incoming/outgoing ledger remains paired.

Positive native exchange cancels against negative exchange before a coarse net
positive part is taken: the retained 0.25°→0.5° accounting finds 159 Sv north
and 194 Sv south of positive transport cancelled over the accepted E3 core.
This is scale dependence of a diagnostic, not permission to add unresolved
gross exchange as an independent sink. Signed components, distances, H and
velocity gradient context, and all regional area/upward-weighted summaries
are in the [E3 statistics](../runs/scientific_analysis/v04o_vertical_exchange_adequacy/original_E3_statistics.json).

## Coeval circulation: conditional evidence, not E3 validation

The retained H2 regional absolute monthly DUACS and relative Argo shear
products cover the January 2004–December 2018 intervals. The processed
monthly input fingerprint, bounds and H2 shared reference velocity were
verified. Start with H2's 404 common footprints, retain authoritative H
fully wet faces and wet paths, and diagnose signed divergence only in the
**304 cells with all four faces**, including **122 deep**. The identical
one-degree graph, original H/areas and mean Ekman transport are used for each
case. The H2 area-weighted original reference-speed quartile is fixed before
restriction to the four-face set. No member of the majority-rapid E3
footprint group has qualified regional four-face support.

| Conditional North Atlantic case | Up of mean (Sv) | Down of mean (Sv) | Mean monthly up (Sv) | Area changing mean direction vs CNES |
|---|---:|---:|---:|---:|
| CNES through H | 32.00 | 23.99 | 32.00 | 0.0% |
| CNES + relative shear | 30.98 | 24.27 | 31.12 | 2.0% |
| Coeval DUACS through H | 30.37 | 22.61 | 114.15 | 13.3% |
| Coeval DUACS + relative shear | 29.20 | 22.73 | 113.21 | 14.7% |

The full regional mean upward change (−8.75%) does not meet the descriptive
10% magnitude rule. Deep changes **13.65 to 11.89 Sv** (−12.9%) on the
regional common support and about **14.9%** of deep area switches mean sign.
This is locally material sensitivity but not a systematic global direction
change or independent validation. The CNES-plus-shear and DUACS-plus-shear
share the same signed shear correction on this fixed graph. Similar mean
vectors do not imply similar local divergence. With monthly DUACS and shear,
the mean of monthly positive divergence exceeds the positive part of the
equal-month mean by **84.01 Sv**; the day-weighted counterpart is also
**84.01 Sv**. Nearly all of this regional averaging effect is already present
without the shear correction. It is not automatically a missing physical
exchange term.

CNES and DUACS can share reference information, while hydrographic shear
is relative rather than independent absolute velocity through H. E3's
0.5° faces and the 1° footprint face locations do not coincide. The retained
V04-I2 surface-only same-date benchmark found upward-rate anomaly RMS
2.53 × 10⁻⁷ s⁻¹ on the projected native operator versus 4.70 × 10⁻⁷ s⁻¹
on P1 on 284 jointly supported cells. That is a geometry/operator scale,
not an error bar transferable to these 304 cells. H's authoritative wet
support and H2's regional restriction remain binding; no North Atlantic
diagnosis is extrapolated to the full extratropics.

## Stratification and thermal closure

At each contributing original native H, use the adjacent measured Argo
pressure brackets, reconstruct absolute T and SP before GSW conversion,
and derive potential-temperature gradient and \(N^2\) using T **and** S.
No extrapolation, convective clipping or renormalization over missing
contributors is allowed. All 180 months were processed. These are resolved
adjacent-bracket stratification estimates of mapped hydrography, not direct
point observations of turbulence or velocity. Original deep-footprint mean
\(N^2\) is **1.05 × 10⁻⁵ s⁻²** area-weighted and **8.17 × 10⁻⁶ s⁻²**
upward-weighted; the corresponding downward-coordinate potential-temperature
gradients are **−0.00416** and **−0.00373 K/m**. The three qualified deep
footprints with relaxation under seven days have upward-weighted N² near
**1.05 × 10⁻⁵ s⁻²** but mixed-sign temperature gradients. Three sample
footprints do not justify a general law; temperature alone would miss
salinity's contribution to stability.

For the V04-A fixed-E3 footprint approximation, coarse net incoming flux
is distributed by overlap area; the base anomaly is incoming-weighted and
combined with the O01-T volume-weighted layer anomaly. This is not a
face-resolved observation of flux covariance. On unchanged rates and common
positive-incoming support:

| Population / weights | Footprints | Zero-base RMS (K/day) | Observed-base RMS (K/day) | Layer covariance zero → observed (K²/day) |
|---|---:|---:|---:|---:|
| All / area | 19,177 | 0.00487 | 0.00197 | −0.001059 → +0.000035 |
| All / upward | 19,177 | 0.01745 | 0.00653 | −0.006819 → +0.000245 |
| Deep / area | 6,028 | 0.00466 | 0.00171 | −0.001038 → +0.000001 |
| Deep / upward | 6,028 | 0.01527 | 0.00555 | −0.005077 → −0.000053 |
| Deep rapid / upward | 3 | 0.03491 | 0.02197 | −0.007705 → −0.002985 |

Deep upward-weighted covariance becomes about **99% less negative**, while
the observed term reinforces the layer in **42%** of deep weighted
cell-months and still damps in the rest. The deep upward-weighted mean
local lag-one of the tendency falls from **0.568 to 0.461**. Near-zero
pooled covariance does not imply zero local exchange, and a pooled sign
can differ from the majority sign of local products. Signed means, RMS,
covariance, support, and persistence are saved without clipping.

The regional sensitivity uses area-base anomalies on the regional operator,
not V04-A's E3 incoming weights. For deep cells, CNES surface fixed-rate
area RMS is **0.00954 K/day** at zero base versus **0.00351** with the
observed base; for DUACS plus shear it is **0.00842 versus 0.00311**.
Thus the base contrast dominates this *mean-rate* comparison. With monthly
DUACS plus shear, multiplying only base-minus-layer anomalies gives
**0.01207 K/day** deep RMS; taking the calendar anomaly of the full
conditional product gives **0.06279 K/day**. The latter includes monthly
transport acting on the resolved background contrast; it is still not
a complete anomalous heat-budget closure or a prescription to add to B0.

V04-B's actual applied observed incoming source is a different native-to-
solver operator with uncovered inflow using zero-base fallback:
**807.79 Sv** observed-supported, **926.44 Sv** total applied incoming
volume (including **118.65 Sv** fallback), over its original 60 months.
It is not substituted for the V04-A footprint tendency here. B1's
experiment showed improved amplitude but left a large observed gap and
persistence/structure deficiencies; V04-C found that a statistical memory
fit did not transfer cleanly to model predictors. V04-N's negative deep
response to an H-linked exchange change is likewise not evidence for a
specific correction. Atmospheric forcing representation and horizontal
transport remain credible contributors to the discrepancy.

G2 found a deep B0 mapping-only artificial residual RMS of **0.000522 K/day**,
whereas G's deep observed heat-budget discrepancy is about **0.0298 K/day**.
The I2 same-calendar regional total observed interaction was about
**0.205 K/day RMS**, versus the G B-midpoint contextual residual about
**0.0925 K/day**. These are different operators, temporal conventions and
supports; neither supplies a confidence interval for the present closure.
The large full-product/prime-only spread and local sign changes preclude an
unqualified rate or damping conclusion. Do not select any alternative by
residual fitting or by minimum damping.

## One recommended next scientific action

**Qualify one independent, absolutely referenced velocity/stratification
matchup before further exchange development.** A minimum useful pilot is
two roughly 1° tiles covering an original North Atlantic deep/rapid site and
a nearby deep slower-exchange reference. Require east/north absolute
velocity, collocated T/SP/pressure, date, QC and spatial/vertical error
covariances, including absolute reference/drift uncertainty. Resolve the
surface through at least 50 m below the local fixed H (nominal pilot budget
0–600 m with ~10 m bins near H), on at least 0.125° spatial sampling across
multiple complete neighboring faces. Seek coeval February 2008–January 2013
monthly summaries with actual sampling counts and monthly uncertainty,
retaining submonthly velocities if available to bound rectification. These
are requested pilot specifications, not a claim that such observations
exist. A minimal 2 × 9 × 9 × 61 × 60 × 6 float32 summary is about **14 MB**
before coordinates, covariance metadata or source profiles; reserve roughly
**30 MB** for summaries only. Without independent absolute coverage the
global rate, rapid-tail reliability and velocity–temperature covariance
remain unidentified. No acquisition or sensitivity is authorized here.

## Reproduction and evidence

Run from the project root using an empty V04-O output directory:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/assess_v04o_vertical_exchange.py
.venv/bin/python experiments/plot_v04o_vertical_exchange.py
```

Actual diagnostic wall time **30.29 s**, process max RSS **1.214 GB**;
study outputs including figures and test logs occupy approximately **116 MB
allocated**. The declared 500 MB working budget and 5 GB storage reserve
passed; final main free space was approximately **222 GB**. No prior
experiment was rerun.

- [Rates and thermal covariance (PDF)](../runs/scientific_analysis/v04o_vertical_exchange_adequacy/figures/rates_and_thermal_exchange.pdf)
  and [regional relaxation (PDF)](../runs/scientific_analysis/v04o_vertical_exchange_adequacy/figures/regional_relaxation.pdf).
- [Comparison metrics](../runs/scientific_analysis/v04o_vertical_exchange_adequacy/comparison_metrics.json),
  [coeval flux diagnostics](../runs/scientific_analysis/v04o_vertical_exchange_adequacy/coeval_exchange.nc)
  and [stratification/thermal diagnosis](../runs/scientific_analysis/v04o_vertical_exchange_adequacy/stratification_thermal.nc).
- **636 Python tests** including focused pairing/thermal checks; Ruff lint
  and formatting and Git integrity passed. Original scientific inputs were
  rehashed without changing historical seals. Supplemental inherited
  geometry support is verified by its exact prior recorded hashes.
- The [final preservation ledger](../runs/scientific_analysis/v04o_vertical_exchange_adequacy/final_preservation_ledger.json)
  records unchanged dependencies and exact document versions; the
  [receipt](../runs/scientific_analysis/v04o_vertical_exchange_adequacy/completion_receipt.json)
  records scientific verification and publication separately.
