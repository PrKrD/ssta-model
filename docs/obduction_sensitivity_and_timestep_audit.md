# Obduction numerical accuracy and physical sensitivity audit

## 1. Executive summary

Seven-day obduction integration is **stable and usable for broad exploratory
comparisons, but not sufficiently resolved for quantitative local exchange or
hotspot conclusions**. February 1979 refinement from seven-day maximum intervals
to one day changes model SST by **0.007431 K active-area RMS**, with a
**0.163129 K maximum**. Much of this is the existing surface/diffusion temporal
error: the corresponding control changes by 0.006574 K RMS. The *incremental
obduction-minus-matched-control response* changes by **0.002368 K RMS** and
0.097396 K maximum. Its one-day response RMS is 0.047634 K, so that resolution
sensitivity is about 4.97% of the response RMS, not a cellwise relative error.

Three-day stepping reduces the model RMS difference from the one-day reference
to 0.002328 K, and the response difference to 0.000748 K. One day is the finest
available comparison, **not an exact coupled solution**. No production timestep
or coefficients were changed.

A predefined source/missing-support omission changes SST by **0.011903 K RMS**;
a high-H-gradient omission changes it by **0.015946 K RMS**. Nevertheless,
well-supported interiors supply **91.97% of the integrated quadratic obduction
sink**, and about 89.95% of the squared endpoint response. The response cannot
be dismissed as solely a northern source-edge artifact. The fastest tail
(τ < 7 days) occupies only 0.00165% of active area and accounts for 0.143% of
the February squared response. Larger but less extreme coefficient regions
are materially important.

The actual study comprised **16 single-month hemisphere solves**, requiring
6.53 seconds total integration time and 8.15 seconds for the numerical/audit
stage on this Mac, excluding figure generation. No second season, two-year
preview or historical experiment was integrated. The clean viewer, fresh user
control, API, source products and seven-day default remain untouched.

## 2. Scientific configuration and scope

The existing equation is retained:

\[
\partial_t\Theta' = \frac{Q'-\gamma\Theta'}{\rho_oc_oH}
 + D_H[\Theta'] - \lambda_{\rm obd}\Theta',
\qquad
\lambda_{\rm obd}=\frac{\max(-S_u,0)}{H},\quad\Theta'_b=0.
\]

Here D_H is the **existing H-dependent spherical finite-volume diffusion
operator**, including its no-flux inactive boundaries and reduced polar cap;
it has not been replaced with a different Laplacian. Positive S_u means
subduction/downward export; negative S_u produces the candidate obduction sink.
Theta_b = 0 is a zero **anomaly** reservoir, not water at 0°C.

| Setting | Value held fixed |
|---|---|
| Grid and domain | Existing 0.5° interactive preview; all 129,365 active cells, including unsupported circulation |
| H | Selected bilinear late-winter de Boyer Montégut H, volume-consistent coarse aggregation |
| Atmospheric forcing | Original 12 standardized historical PCs and raw year-round turbulent regression maps; February value held fixed throughout February |
| Surface gamma | 16.072239642825945 W m⁻² K⁻¹ |
| Kappa | 1000 m² s⁻¹ |
| Density / heat capacity | 1025 kg m⁻³ / 3990 J kg⁻¹ K⁻¹ |
| Initial state | The same coarse observed January 1979 SSTA for every case |
| Integration interval | 1979-02-01 00:00 UTC to 1979-03-01 00:00 UTC, 28 Gregorian days |
| Numerical update | Existing joint backward-Euler forcing, surface damping, diffusion and optional obduction diagonal |
| Advection | Disabled in every case; zero advection substeps |
| Saved temperatures | Initialization and one monthly endpoint per case; no daily/substep states |

The study's tracked [protocol](../configs/obduction_sensitivity_audit.toml)
was written before looking at SST differences. No ERA5 skill score was used to
select masks, coefficients or intervals. The user's fresh **Preview 002 · Control**
was only read for verification: its February field matches the computed
seven-day C0 **exactly in float32 in both hemispheres**. Its later states were
not borrowed to manufacture a different season's obduction initialization.

The workflow follows the existing [obduction implementation](obduction_only_implementation.md),
[physical sensitivity audit](circulation_physical_sensitivity_audit.md),
[circulation preparation](mean_circulation_preparation.md),
[preview implementation](interactive_sst_preview.md),
[performance review](sst_performance_and_fast_preview.md) and
[Static/history reset](experiment_reset_and_static_viewer.md).

## 3. Coefficient provenance and exact verification

Input: [prepared circulation](../data/processed/mean_circulation_era5_1979_2025.nc),
53,090,675 bytes, unchanged SHA-256:

`75491b510183ea102b00a9e60b0a2473c32eaae6f344f34ef63f2bba90c21bfd`.

It combines equal-month 1979–2025 ERA5 mean stresses, declared 1992–2002
Maximenko/Niiler geostrophy and fixed de Boyer maximum-month MLD. These are
noncoeval backgrounds; reproducibility does not establish their joint physical
representativeness. Units were checked directly: S_u is m/s, H metres, lambda
s⁻¹, Gamma W m⁻² K⁻¹. Native lambda and Gamma reproduce their defining formulas
at relative tolerance 2e-14. No circulation, H, forcing or regression preparation
was repeated.

For each completely supported coarse active block:

\[
\lambda_c=\frac{\sum_i A_i\max(-S_{u,i},0)}{\sum_i A_iH_i},\quad
H_c=\frac{\sum_i A_iH_i}{\sum_i A_i},\quad
\Gamma_c=\rho_oc_oH_c\lambda_c.
\]

The positive part is taken **before** summation. The audit independently
reconstructs coarse fields and requires exact array equality with the current
cache, including NaNs and every support/zero/positive flag. Coarse wet areas and
volumes agree with independent native sums within 2e-14 relative tolerance.
The integrated exchange Σ V lambda differs by only **1.56e-16 north** and
**1.17e-16 south** relative to the retained native children.

Every coarse distribution statistic is **exactly equal** to the archived
validated [coefficient audit](archive/experiment_evidence/runs/obduction_only_validation/coefficient_audit.json).
Cache relocation/history reset caused no physical discrepancy. Cache identities
and every source/product hash are retained in the ignored audit summary and
cached provenance. No diagonal, solver matrix or result from the interactive
runner is reused for these diagnostic solves; each case has its own stepper.

Base preview cache identity: `59956ce365fc664677ce92f0d2fc4988a2ab6eddea3c22c61640dee1dc877c92`.

Obduction extension identity: `077e93255a95e80fa8030d743787ba8ce4b9e7089034a8f3baa4b8e5d37317f9`.

## 4. Support, distributions and hotspots

| Quantity | North | South |
|---|---:|---:|
| Active coarse cells | 60,172 | 69,193 |
| Supported / positive / known-zero cells | 26,162 / 18,477 / 7,685 | 52,810 / 39,479 / 13,331 |
| Unsupported active cells | 34,010 | 16,383 |
| Supported area, million km² | 59.135 | 117.248 |
| Active area supported | 66.685% | 84.032% |
| Maximum lambda, s⁻¹ | 1.965796e-6 | 1.223085e-6 |
| Maximum Gamma, W m⁻² K⁻¹ | 3146.007 | 922.782 |
| Shortest positive timescale, days | 5.88773 | 9.46302 |
| Positive τ weighted p5 / median / p95, days | 94.81 / 883.14 / 13342.51 | 85.16 / 629.09 / 10256.11 |
| Gamma weighted median / p95 / p99, W m⁻² K⁻¹ | 2.163 / 57.313 / 155.794 | 4.64 / 81.10 / 179.48 |
| Supported area Gamma > surface gamma | 17.509% | 26.171% |

Total supported area is **176.383 million km²**, 77.291% of active area.
Known-zero exchange occupies 21.411% of active area; positive exchange occupies
55.880%; 22.709% is unsupported. Unsupported addition is omitted numerically,
but physical coefficients remain NaN, not zero. All those SST cells remain in
the original surface/diffusion solve. Positive-timescale percentiles exclude
known zero (infinite time) and unavailable values. The native field retains its
maximum lambda 2.99207e-6 s⁻¹ and shortest timescale 3.86825 days; those are not
the weaker coarse extrema.

The strongest coarse lambda is at **77.125°N, 356.625°E**: τ=5.888 days,
Gamma=3138.90 W m⁻² K⁻¹, native H slope up to **6.386 m/km**, two grid steps
from missing ocean velocity and 51 steps from classified land. It is both
C2- and C3-omitted. The largest Gamma is a separate location because H varies.
The southern strongest lambda at **44.625°S, 68.125°E** has τ=9.463 days,
Gamma=810.36, slope up to **0.992 m/km**, 14 taxicab steps from missing velocity
and 21 from land. It is C3-omitted but not C2-omitted: strong exchange also occurs
away from source edges. These taxicab distances differ deliberately from the
old report's Euclidean index distances; neither is a distance in kilometres.

## 5. Isolated backward-Euler error

For one initially unit anomaly and constant lambda, the exact remaining fraction
is exp(−T/τ). Backward Euler with n=ceil(T/max_days) equal intervals retains
(1+T/(n τ))⁻ⁿ. Absolute error below is in K per initial 1 K. Relative error is
excess remaining anomaly / exact remaining anomaly, **not** the fractional
error in the amount removed. A very large relative remainder error can accompany
a small absolute error after nearly complete decay.

Seven elapsed days: remaining fractions (initial anomaly = 1 K).

| τ, days | Exact | BE ≤7 d | BE ≤3 d | BE ≤1 d |
|---|---:|---:|---:|---:|
| 4.0 | 0.17377394 | 0.36363636 | 0.25193177 | 0.2097152 |
| 6.0 | 0.31140322 | 0.46153846 | 0.373248 | 0.33991668 |
| 10.0 | 0.4965853 | 0.58823529 | 0.53303852 | 0.51315812 |
| 30.0 | 0.79188957 | 0.81081081 | 0.79875267 | 0.79490811 |
| 90.0 | 0.92517 | 0.92783505 | 0.92608742 | 0.92556691 |
| 365.25 | 0.98101752 | 0.98119543 | 0.98107733 | 0.98104322 |
| 100000000.0 | 0.99999993 | 0.99999993 | 0.99999993 | 0.99999993 |

Twenty-eight elapsed days: **absolute error / relative remainder error (%)**.

| τ, days | Exact remainder | BE ≤7 d | BE ≤3 d | BE ≤1 d |
|---|---:|---:|---:|---:|
| 4.0 | 0.00091188197 | 0.0165733 / 1817.48% | 0.00404845 / 443.967% | 0.0010224 / 112.12% |
| 6.0 | 0.0094035626 | 0.035973 / 382.547% | 0.0123077 / 130.884% | 0.0039467 / 41.9703% |
| 10.0 | 0.060810063 | 0.0589203 / 96.8924% | 0.0238932 / 39.2916% | 0.00853329 / 14.0327% |
| 30.0 | 0.39324072 | 0.0389527 / 9.90555% | 0.016467 / 4.1875% | 0.00603022 / 1.53347% |
| 90.0 | 0.73263247 | 0.00847826 / 1.15723% | 0.00348196 / 0.475267% | 0.00125805 / 0.171717% |
| 365.25 | 0.92620487 | 0.000672056 / 0.0725601% | 0.000270809 / 0.0292386% | 9.70254e-05 / 0.0104756% |
| 100000000.0 | 0.99999972 | 9.76996e-15 / 9.76996e-13% | 3.88578e-15 / 3.9968e-13% | 1.33227e-15 / 1.33227e-13% |

All these positive-coefficient cases are stable: backward Euler retains a
positive value no larger than initialization. It nevertheless underestimates
isolated decay. Three- and one-day steps improve it without making the method
exact. For τ=6 days over February, even one-day stepping leaves about **42% more
than the small exact remainder**, an absolute error 0.00395 K per initial 1 K.
The weak case's differences are near floating-point precision.

These isolated tests do not authorize exponentiating the sink separately from
coupled diffusion/forcing. That would change the integration method. The actual
study uses the unchanged joint implicit solver.

## 6. Actual-model temporal refinement

The seven-/three-/one-day policies use **4 × 7 days**, **10 × 2.8 days**, and
**28 × 1 day**, respectively. All cases share the exact initial field, forcing,
H, masks, gamma, kappa and final timestamp. Each obduction run has a control
with its own matching interval. One-day results are the numerical reference.

| Field compared, coarser minus one-day | North RMS / maximum, K | South RMS / maximum, K | Global RMS / maximum, K |
|---|---:|---:|---:|
| C0, seven days | 0.007318 / 0.108027 | 0.006054 / 0.077473 | 0.006574 / 0.108027 |
| C1, seven days | 0.008095 / 0.108123 | 0.006977 / 0.163129 | **0.007431 / 0.163129** |
| C1, three days | 0.002530 / 0.034134 | 0.002189 / 0.051031 | **0.002328 / 0.051031** |
| Matched C1−C0 response, seven days | 0.002344 / 0.070814 | 0.002382 / 0.097396 | **0.002368 / 0.097396** |
| Matched C1−C0 response, three days | 0.000739 / 0.022247 | 0.000754 / 0.031024 | 0.000748 / 0.031024 |

Global statistics combine individual wet-area weights, not arithmetic means
of hemisphere RMS values. The seven-day versus one-day global C1 correlation
is 0.999892; C1 spatial variance is 0.247859 versus 0.246553 K². High correlation
does not erase meaningful local errors.

| Seven-day C1 versus one-day region | North RMS, K | South RMS, K |
|---|---:|---:|
| Gamma > surface gamma | 0.012219 | 0.010172 |
| Positive Gamma ≤ surface gamma | 0.006509 | 0.005701 |
| Well-supported interior | 0.007292 | 0.007305 |

The northern maximum occurs at **41.125°N, 140.125°E**, where obduction is
unsupported. It therefore cannot be attributed to a locally strong lambda.
The southern maximum occurs at **38.125°S, 306.125°E**, τ≈25.22 days, outside
both omission masks. The total temporal error includes forcing/damping/diffusion
and their interaction with exchange. Matched-response differences isolate the
increment more clearly, without proving additive separation of all errors.

Three days reduces the global model discrepancy by about **69%** relative to
seven days; matched-response discrepancy falls about **68%**. This is evidence
of refinement, not a formal convergence-order estimate or an exact-error bound.

## 7. Geographic diagnostics and predeclared masks

All classification is on original validated fields before considering SST
response. Native H-gradient magnitude uses centred cyclic longitude derivatives
with R cos(latitude), coordinate-aware latitude derivatives and R=6,371,000 m.
A missing neighbour leaves the derivative unknown; no land/missing depth is
substituted by zero. The global native supported, wet-area-weighted H-gradient
p95 is **0.596806 m/km**. This includes native valid support before the strict
coarse support selection.

Four-face taxicab distances are periodic in longitude and bounded in latitude.
Seeds for missing combined circulation are **ocean cells** lacking a finite
geostrophic-plus-Ekman vector. Land is a separate seed set. Two/four rings mean
native grid-index steps, not isotropic distance or connected-water-path distance;
proximity may cross narrow land. The Maximenko source-centre limits are
−66.5° and +77.5°, with a predeclared one-degree latitude strip.

A coarse classification is true if **any active native child** qualifies. A
coarse omission applies only where the original strict coefficient is supported
and positive. Whole-block omission makes the approximation explicit; the native
criterion is not interpreted as an exact fractional new exchange coefficient.

| Diagnostic category | Area, million km² | Percent of full active area |
|---|---:|---:|
| Within two native steps of missing combined ocean velocity | 3.482 | 1.526% |
| Within four steps | 11.580 | 5.074% |
| Within four steps of classified land, on strict support | 0.00795 | 0.00348% |
| Original source-latitude strips | 0.1293 | 0.05667% |
| Any high-H-gradient child, including zero-coefficient blocks | 10.893 | 4.773% |
| Within four steps of unavailable native S_u | 16.156 | 7.079% |
| Well-supported interior | 164.804 | 72.217% |

Interior excludes four-step missing-velocity proximity, original source strips,
four-step land proximity and unknown-H-gradient children. There are no unknown
H-gradient children within the retained strict coarse support. Categories
otherwise overlap; their percentages must not be summed. The tiny coastline
category is conditional on already strict S_u/coarse support and does **not**
show that coastal missing data are harmless or absent.

A relevant distinction: missing *combined* velocity also includes the artificial
±20° H/model cutoff. A post-classification decomposition of the **unchanged C2
mask** separates it from original missing geostrophy. North C2 omits 3.494 million
km² near missing geostrophy and 0.608 million km² near the tropical cutoff only;
south omits 3.696 and 0.995 million km². Their original-exchange shares are
18.053% plus 0.295% north, 5.384% plus 0.301% south. No other C2 component
remains. The original source-latitude strips themselves account for only **0.85%**
of retained exchange, **0.93%** of absolute anomalous-heat exchange, **0.73%** of
the quadratic sink and **0.63%** of squared endpoint response.
Most omitted exchange concerns missing geostrophic support, but C2 is
**not a pure experiment on the northern Maximenko latitude boundary**.

## 8. Physical sensitivity definitions and omitted exchange

| Case | Definition | Maximum interval |
|---|---|---:|
| C0 | Original surface/damping/diffusion only | 7, 3, 1 day policies |
| C1 | Original unchanged strict-support obduction | 7, 3, 1 day policies |
| C2 | C1, omitting positive sink in the four-ring missing-combined-velocity OR source-latitude-strip category | 1 day |
| C3 | C1, omitting positive sink in blocks with any native H-gradient ≥ native supported p95 | 1 day |

C2/C3 are **diagnostic omissions, not corrected coefficients**, and are compared
with one-day C1 and C0. The original physical lambda/support arrays are preserved
with separate omission masks; no capping, smoothing, renormalizing or missing-cell
activation occurs. Whole-domain diffusion connections remain. Omission does not
claim that incoming water or physical exchange is absent.

| Omission | North omitted active area / original exchange | South omitted active area / original exchange | Global omitted active area / original exchange |
|---|---:|---:|---:|
| C2 | 4.625% / 18.347% | 3.362% / 5.686% | **3.853% / 9.150%** |
| C3 | 3.008% / 35.443% | 3.449% / 20.098% | **3.278% / 24.296%** |

“Original exchange” is Σ V lambda = Σ A max(−S_u,0) over retained supported
blocks, in m³/s; it is not actual anomalous heat flux. C2/C3 overlap (about
0.510 million km²), so their separate sensitivities are not additive.

## 9. Physical sensitivity results

| Monthly field difference | North RMS / maximum, K | South RMS / maximum, K | Global RMS / maximum, K |
|---|---:|---:|---:|
| C1−C0, one day | 0.053065 / 1.185381 | 0.043833 / 1.253776 | **0.047634 / 1.253776** |
| C2−C1 | 0.016876 / 0.710429 | 0.007121 / 0.235908 | **0.011903 / 0.710429** |
| C3−C1 | 0.019282 / 0.557847 | 0.013402 / 0.549684 | **0.015946 / 0.557847** |

Global response RMS is 0.044531 K for C2−C0 and 0.043150 K for C3−C0.
It falls only about **6.51%** and **9.41%**, respectively, compared with C1−C0.
Local sensitivity is substantial, especially north; this is not evidence that
the omitted cells were wrong or that either diagnostic variant is preferable.
An RMS of a difference is not a linearly attributable fraction of another RMS.

One-month global spatial-variance reductions relative to matched C0 are
**9.334% C1**, **8.454% C2**, and **8.371% C3**. These are February endpoint
statistics, not reproductions or explanations of all the earlier two-year
variance reduction. The broad response survives both diagnostic omissions.

## 10. Is the damping localized or widespread?

The audit observes each unchanged implicit solve in memory and accumulates
actual −lambda Theta_new, absolute exchanged anomalous heat, and the positive
quadratic sink. No substep temperature is saved. The latter two diagnostics are:

\[
E_{abs}=\int \rho_oc_o\sum_i \mathcal V_i\lambda_i|\Theta'^{new}_i|\,dt,
\quad
Q_{sink}=\int \rho_oc_o\sum_i\mathcal V_i\lambda_i(\Theta'^{new}_i)^2\,dt.
\]

Q_sink is the contribution to decay of the half-quadratic anomaly measure
(ρcp/2)Σ V Theta², with units J K, **not ordinary heat content**. Absolute
exchange avoids cancellation between warming cold anomalies and cooling warm
anomalies. Endpoint squared-response shares use Σ A(C1−C0)² and include
redistribution by diffusion, so they are not direct local sink attribution.

| Category | Active area | Original exchange share | Absolute anomalous-heat exchange share | Quadratic sink share | Squared endpoint-response share |
|---|---:|---:|---:|---:|---:|
| Gamma = 0, supported | 21.411% | 0 | 0 | 0 | 2.22% |
| 0 < Gamma ≤ surface gamma | 37.897% | 15.92% | 16.97% | 16.91% | 10.06% |
| Gamma > surface gamma | 17.983% | 84.08% | 83.03% | 83.09% | 86.40% |
| Top 5% of positive-Gamma area | 2.795% | 38.31% | 35.92% | 33.84% | 43.91% |
| Within four missing-velocity rings, including valid zero | 5.074% | 9.15% | 8.42% | 8.03% | 8.72% |
| Well-supported interior | 72.217% | 90.85% | 91.58% | 91.97% | 89.95% |
| Unsupported exchange | 22.709% | Not a physical zero | 0 applied sink | 0 applied sink | 1.32% |

The positive-Gamma area p95 threshold is **91.4338 W m⁻² K⁻¹**, determined
before any solve. Strong Gamma regions dominate the measured response, but
these cover nearly 18% of full active area. Top-five-percent positive coefficients
are influential yet account for less than half the response and sink. The
fastest τ<7-day cells contribute only 0.143% of squared response; τ<30-day cells
cover 0.263% of active area and contribute 17.11%. Thus the tiny most extreme
lambda tail alone does not explain the broad damping.

The original northern and southern interiors contribute 84.67% and 96.62% of
their respective quadratic sinks. The extreme southern interior hotspot is
therefore not merely an isolated exception to a northern-boundary explanation.
Coefficients are not the whole story: actual damping depends on the evolving
anomaly, H-dependent heat capacity and forcing/diffusion interactions.

Descriptive longitude sectors (not land-aware basin masks) assign about **53.8%**
of squared response to −80…20°E, **15.5%** to 20…120°E, **12.2%** to
120…180°E and **17.2%** to −180…−80°E, on supported ocean. These rectangular
sectors only suggest regional concentration; they are not exact Atlantic,
Indian or Pacific basin attribution. Together they omit the 1.32% response on
unsupported cells. No extra basin experiment was run.

## 11. Heat and quadratic budget validation

The passive diagnostic wrapper returns the **unchanged solver state and
information**. Tests recover bitwise-identical results with and without the
wrapper, frozen identical initial/forcing arrays, and the original support.
Each case has independent stepper/matrix caches; the original coefficient is
not mutated. The existing local and whole-month budget checks also remain active.

One-day C1 integrated terms (10²⁰ J):

| Term | North | South |
|---|---:|---:|
| Atmospheric forcing | −2.74422 | −1.55918 |
| Surface damping | +8.21945 | +0.49391 |
| Obduction | +4.91158 | −6.09605 |
| Global-in-hemisphere diffusion | Approximately zero | Approximately zero |
| Heat-content change | +10.38681 | −7.16132 |

Positive obduction anomalous heat north is expected when cold anomalies relax
toward zero; it does not contradict a damping sink. Warm/cold signed terms are
kept separately. Diffusion redistributes heat but does not create net heat over
a complete hemisphere.

Across all 16 cases, the maximum local solver residual is **3.98e-8 W/m²**
(existing limit 1e-6), and the maximum existing normalized whole-month residual
is **1.11e-12** (limit 1e-8). The independent signed-heat ledger's maximum relative
residual is **3.36e-11**; its normalization uses absolute *net hemispheric term*
magnitudes, distinct from the solver's cancellation-resistant scale. The
independent quadratic ledger closes within **1.44e-12**, including the negative
backward-Euler numerical-dissipation term
−(ρcp/2)Σ_steps V(Theta_new−Theta_old)². Numerical closure is excellent,
but it neither removes timestep truncation error nor validates the closure's
physical assumptions.

## 12. Computational cost, outputs and reproducibility

| Timed integration | North seconds | South seconds |
|---|---:|---:|
| C0 seven / three / one day | 0.142 / 0.321 / 0.493 | 0.145 / 0.321 / 0.588 |
| C1 seven / three / one day | 0.138 / 0.256 / 0.556 | 0.176 / 0.445 / 0.641 |
| C2 / C3 one day | 0.560 / 0.552 | 0.602 / 0.589 |

Single measurements, not repeated benchmarks. BLAS/OpenMP/Accelerate were set
to one thread. Peak process RSS was about **752 MB** (717 MiB). No large parameter
sweep or extra model case was run after these results answered the questions.
Read-only summary/figure regeneration and synthetic tests are separate from
that integration time.

Run the offline protocol once into its dedicated ignored directory:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python experiments/audit_obduction_sensitivity.py
```

An existing output directory is refused to avoid silently overwriting evidence.
To regenerate tables/maps from saved monthly endpoints **without integration**:

```sh
python experiments/audit_obduction_sensitivity.py --summarize-only
```

[Diagnostic calculations](../src/ssta_model/analysis/obduction_sensitivity.py)
reuse the current cache, coarse obduction aggregation and joint solver; the
[thin command](../experiments/audit_obduction_sensitivity.py) does not call the
API or register runs. [Focused tests](../tests/test_obduction_sensitivity.py)
cover analytic decay/intervals, cyclic grid distances, spherical H gradients,
positive-part/volume aggregation, omission semantics, original coefficient
immutability, unchanged solver states, heat/quadratic accounting and weighted
summaries that never integrate or mutate saved endpoints.

Artifacts under [the ignored audit directory](../runs/obduction_sensitivity_audit/)
include machine-readable summary/provenance, original execution-source snapshot,
original coefficient/support plus distinct C2/C3 masks, initialization and monthly
endpoints, and five figures:

- [Seven-day minus one-day SST](../runs/obduction_sensitivity_audit/timestep_7_minus_1.png).
- [Original obduction response](../runs/obduction_sensitivity_audit/obduction_response.png).
- [C2 omission sensitivity](../runs/obduction_sensitivity_audit/C2_source_edge_omission.png).
- [C3 omission sensitivity](../runs/obduction_sensitivity_audit/C3_H_gradient_omission.png).
- [Support and omission masks](../runs/obduction_sensitivity_audit/support_and_omission_masks.png).

Maps share NH/SH symmetric p99 colour limits within each difference figure;
values and reported maxima are not clipped. White means inactive/omitted SST
support. Important findings are preserved numerically in this tracked report,
so loss of ignored figures/arrays in a later cleanup does not erase conclusions.
The snapshot/hash identifies the actual executed scientific source; subsequent
passive summary/validation refinements have their own code hash. This explains
why an execution hash can differ from the finally committed diagnostic module.

All **79 recorded scientific/cache/history files** were unchanged after the
numerical audit; original source/history hashes were checked again during final
summarization. The new API catalogue was not modified. The user's fresh control
remains present, old experiments remain retired, and Static definitions/globe
were not edited. No frontend tests were needed because no frontend code changed.
Python tests and Ruff results are recorded below after final verification.

## 13. Physical interpretation and remaining uncertainty

1. **Reservoir memory:** zero subsurface anomaly necessarily relaxes both signs
   toward climatology. It cannot return an earlier anomaly, represent thermal
   memory or reproduce re-emergence. This is an explicit strong assumption.
2. **Surface-damping independence:** the empirical air–sea gamma and this extra
   closure have not been shown independent. Their numerical sum is well-defined;
   possible physical/statistical overlap is unresolved, not established double
   counting and not a reason to recalibrate gamma from this month.
3. **Exchange reliability:** sharp fixed H gradients, mean geostrophic transport
   and divergence, original data edges and noncoeval inputs can create large
   rates. Interior exchange remains strong after edge omission; removing an
   arbitrary boundary strip cannot certify the remainder.
4. **Incomplete support:** no coefficient does not imply zero physical exchange.
   The model's omission there is a transparent limitation. Diffusion carries
   responses into zero/unsupported cells, explaining their nonzero SST differences.
5. **Coarse covariance:** volume-consistent lambda preserves uniform-temperature
   integrated exchange, but loses subgrid exchange–temperature covariance. A
   block's physical sink can be misrepresented even if coefficient sums conserve.
6. **Short duration:** all attribution is for February's initial state and forcing.
   It cannot establish seasonal or two-year attribution. A second season would
   require a genuinely matched prior obduction trajectory; the fresh control
   alone does not provide it, so no inconsistent restart was invented.
7. **Numerics versus science:** solver residuals establish discrete closure;
   timestep refinement establishes sensitivity toward the chosen finest scheme.
   Neither proves the closure correct. No short-term ERA5 RMSE was used as a
   scientific acceptance or calibration criterion.

## 14. Recommendations and combined-model readiness

**Timestep:** keep the current seven-day UI default unchanged in this task, with
its exploratory limitation explicit. Prefer **at most one day** for the next
quantitative obduction comparison; three days is a useful lower-cost intermediate
and materially closer to one day, but retains up to 0.051 K local discrepancy.
One-day stepping still needs targeted finer/exact-reference checks if accurate
fast-hotspot decay is the objective. There is no evidence here that seven days
is adequate for local exchange magnitudes or long-term accumulated errors.

**Coefficients:** retain the original, unmodified C1 candidate and support for
the next research comparison. Preserve C2/C3 as diagnostic robustness cases,
not replacement physical products. Do not clip strong coefficients or promote
an omission because it reduces damping or changes observational agreement.

**Combining processes:** the current findings justify designing a short,
controlled numerical coupling study, **not declaring a combined scientific
model validated or implementing it here**. First document the tracer/mass budget,
which exchange is counted once, compatible boundary/support semantics, timestep
choice and reservoir interpretation. Resolve or explicitly bracket gamma/closure
independence and suspect coefficients. Combined advection/obduction remains
hard-disabled; original numerical kernels, physics and application are unchanged.

## 15. Final verification

**215 Python tests passed**, including 16 new diagnostic tests. `ruff check .`
and `ruff format --check .` passed. Existing numerical tests were not weakened.
The inherited Starlette/httpx test-client deprecation warning remains; no new
dependency was added. Frontend/API source and Static definitions are unchanged.


