# V04-G — Observed fixed-layer heat-budget residual diagnosis

**6 December 2026. Offline diagnosis completed; no ocean integration, residual fit,
new EOF search or physical/default change.** Annual24 remains the experimental
atmospheric reference, V02-R the original accepted numerical reference and F72 a
preserved historical alternative. Large approximate budget discrepancies remain
in intermediate/deep H, but neither their exact physical amplitude nor a unique
anomalous geostrophic source is identified by these observations.

## Question, sources and scope

Where, when and by how much does the represented fixed-layer anomaly budget fail
to explain mapped observed changes? [The definition](../configs/v04g_observed_heat_budget.toml)
retains one fixed-H prognostic architecture, original CNES/E3 mean flow, paired
exchange, gamma=16.072239642825945 W/(m² K), kappa=1000 m²/s, rho=1025 kg/m³ and
cp=3990 J/(kg K). Existing runtime equations, solver parameters, forcing preparation,
references and original experimental products are unchanged.

Context and authoritative qualifications are [O01-T](o01t_argo_potential_temperature.md),
[O02](o02_statistical_evaluation.md), [V03-C](v03c_temperature_variability_budget.md),
[V03-F](v03f_radiative_forcing.md), [V03-G](v03g_surface_feedback.md),
[V03-H](v03h_effective_surface_exchange.md), [V04-A](v04a_subsurface_anomaly_diagnosis.md),
[V04-B](v04b_prescribed_subsurface.md), [V04-D](v04d_unreconstructed_atmospheric_forcing.md),
[V04-E](v04e_atmospheric_representation.md), [V04-F](v04f_f72_historical_forcing.md),
[notation](notation.md), the unchanged updated Czaja notes and [M01](m01_storage_cleanup_completion.md).
Use the original January 2004–December 2018 qualified O01-T potential-temperature
anomalies: native-H integration and original physical-volume observation operator.
The historical in-situ/PSS78/provider qualification, flagged mapped estimate,
spatial smoothing and missing observational error covariances remain. These are
not instantaneous, independently resolved measurements of native model tracer.

## Physical-time alignment

Actual decoded timestamps are exact calendar midpoints, e.g. 16 January 2004
12:00, 15 February 2004 12:00 and 16 March 2004 12:00. Bounds are contiguous real
calendar months. All 180 maps supply **179 adjacent intervals**, with durations
29.5–31 days; no missing endpoint is replaced with zero or a model month-end state.
For maps T_i at t_i, observed tendency is (T_{i+1}−T_i)/(t_{i+1}−t_i) in K/day.

Treat monthly atmospheric means as constant over their calendar months. Between
successive midpoints their exact *assumed* interval mean is
(L_i Q_i+L_{i+1} Q_{i+1})/(L_i+L_{i+1}), using actual month lengths. This is not
exact integration of instantaneous observed forcing. State-dependent advection,
exchange, diffusion, damping and the mapped V04-A incoming source use the same
trapezoid of endpoint diagnostic values. This is exact for a linearly interpolated
linear term, but not an exact submonthly integral of nonlinear transport limiting.
Unresolved submonthly covariance is part of the residual uncertainty.

A single longer-interval sensitivity spans **three midpoint gaps**, nonoverlapping:
59 intervals. Every component integral is summed with its actual constituent
duration before division; residuals and observed differences are treated identically.
Independent reassembly checks this against endpoint differences. In each original
five-year block there are 59 adjacent within-block intervals; the two cross-block
intervals remain in the whole-record primary analysis but are not spliced into a
block. No disconnected samples are concatenated for spectra.

Primary moments/covariances use actual interval-duration weights followed by
original physical-overlap-area statistical weights. ACF and saved spatial-pair
Pearson correlations retain the original equal-month-sample convention, with
explicit sample counts. Periodograms use the equal-month index at12/year: a
descriptive approximation for these nonuniform actual-calendar intervals, not
continuous-time spectral validation.

## Observation-to-operator mapping and support

Let W contain original native-H overlap volumes (footprints by computational
cells), V_obs=W1 and R=diag(1/V_obs)W. The primary lift is
P=diag(1/(W^T1))W^T on represented overlap only. It preserves constants and the
**represented-overlap-volume** integral before masking; it does not reconstruct
unobserved full model volumes. Require full observational overlap coverage of
every used model cell and complete nonzero stencil contributors. All other
observed-tracer values remain missing. No partial-support renormalization or
new 0.5-degree observational resolution is claimed. Original footprint layer means
already combine different native H: this lift cannot recover H-dependent
subfootprint profiles, and native-H integration/coarse averaging need not commute.

Only85,116 of129,365 active computational cells meet full coverage. RPT round-trip
retains20,442 footprints (93.7065% of original common area), with0.0480922 K RMS
and1.96527 K maximum error. This is an approximation, not an exact native inverse.
The bounded alternative assigns each cell its largest-overlap-volume footprint;
it preserves constants but is not claimed volume-conservative. Both use exactly
the same complete-coverage mask. No fitted spatial interpolation or residual field.

Original E3 finite-volume MUSCL snapshot and paired exchange are evaluated on
these observed-state lifts, without advancing time. Unknown artificial **incoming**
tracer is left missing, never borrowed from a simulated control; outgoing tracer
can be evaluated where its full observed stencil exists. Original S01 donor/
reconstruction dependency masks and paired accounting are reused. Constant-field
advection/diffusion and represented-volume identities pass; instantaneous paired
identity discrepancy is9.53e-16. Original geographically varying-H harmonic-face
diffusion is applied, propagating all missing-face dependencies rather than
assigning unknown temperature zero. Internal numerical placeholders in masked
operations never become retained physical values.

The original **22,052 O02 footprints are not altered**. Full products retain those
coordinates and an explicit extra diagnostic mask:18,513 footprints,86.4856% of
original common area. The following coverage fractions are essential:

| Original group | Diagnostic footprints | Retained original group area fraction | B alternative−primary residual RMS K/day |
|---|---|---|---|
| Global | 18513 | 0.864856 | 0.00697319 |
| H_lt50 | 184 | 0.366025 | 0.00375873 |
| H_50_150 | 12423 | 0.861483 | 0.00697407 |
| H_ge150 | 5906 | 0.929877 | 0.00707894 |
| fully_supported_interior | 17683 | 0.964142 | 0.00709405 |
| support_boundary_adjacent | 55 | 0.0313211 | 0.00644233 |

Only36.60% of shallow area and3.13% of boundary-adjacent area survive: shallow
results are restricted, and boundary-adjacent findings are **not representative**
of the original boundary group. Deep coverage is92.99% and original fully
supported-interior coverage96.41%. The residual mismatch is therefore well
represented in the declared deep/interior subsets, not established everywhere.
Alternative mappings change advection by0.008253 K/day RMS; full B residual fields
differ by0.006973 K/day overall and0.007079 deep. This is material uncertainty,
not evidence for a uniquely recoverable native heat budget.

## Predefined budget definitions and unchanged anomaly references

All A/B/C comparisons use identical support and179 intervals:

- **A:** annual24 turbulent+Ekman, explicit gamma, mean advection, paired zero-base
  relaxation and diffusion, all evaluated on observed fields.
- **B:** replace both atmospheric fields with original raw targets; retain gamma.
- **C:** B without the additional explicit gamma term. Raw turbulent exchange still
  contains SST-dependent feedback: C does not physically remove that feedback.
- **A_D/B_D/C_D:** add the qualified full180-month V04-A incoming anomaly tendency,
  retaining the full original exchange sink. This is its explicit footprint
  allocation approximation, not the actual coarse V04-B source.
- **B_rad/C_rad** and their D counterparts: one bounded raw net-radiation
  sensitivity, using verified net downward shortwave/longwave means. No radiation
  regression or runtime inclusion is implemented.

Raw/annual24 source calendars remain1979–October2026; original fixed background
surface-gradient/mean-Ekman conventions remain1979–2025. Argo uses2004–2018 local
calendar means. New raw and annual24 fields independently reproduce every original
2008–2013 monthly runtime field within4.16334e-17 K/day. Radiation subtracts the
original full574-month calendar reference, not an arbitrary experiment mean.
Rejected pressure-radiation reconstruction does not imply raw radiation is irrelevant.

The limited **B_common_reference** sensitivity subtracts only the2004–2018 raw
source calendar means, holding the observed-state terms fixed; primary sources
are untouched. No trend removal or arbitrary residual recentering is used.
Signed means are retained, including finite-window offsets and nonlinear/reference
noncommutation. This diagnoses operational *anomaly* budgets, not absolute heat
budgets or seasonal mean-state storage.

V04-A covers805.353 Sv of the original926.438 Sv applied net incoming transport
on original O02 support. The added diagnostic restriction retains654.694 Sv,
**70.6679% of full incoming transport**, without renormalization. Zero applied
incoming flux is distinguished from missing base observations. The exact V04-B
coarse applied source is separately reused only over its60 original months:
59 aligned intervals, including its documented partial-coverage zero-anomaly
fallback. That fallback is not an observed zero, nor extrapolated to2004–2018.

## Residual magnitudes and physical accounting

R=observed tendency−sum(diagnosed tendencies). Positive R means warming not
explained by the chosen represented budget. The table reports duration/area-weighted
local residual RMS; observed total tendency is a different quantity.

| Budget / RMS K/day | Global | H_lt50 | H_50_150 | H_ge150 |
|---|---|---|---|---|
| A | 0.0286317 | 0.0150182 | 0.0283916 | 0.0296778 |
| B | 0.0289327 | 0.0164017 | 0.0287451 | 0.0298268 |
| C | 0.0287082 | 0.0155207 | 0.0284835 | 0.0297078 |
| A_D | 0.0280108 | 0.0148527 | 0.0277639 | 0.02906 |
| B_D | 0.0282802 | 0.0162034 | 0.0280802 | 0.0291907 |
| C_D | 0.0281086 | 0.015406 | 0.0278784 | 0.029107 |
| B_rad | 0.0289794 | 0.0167963 | 0.0287989 | 0.0298478 |
| C_rad | 0.0287576 | 0.015943 | 0.0285411 | 0.0297286 |
| B_D_rad | 0.0283239 | 0.0165996 | 0.0281306 | 0.0292095 |
| C_D_rad | 0.028155 | 0.0158281 | 0.0279327 | 0.0291256 |
| B_mapping_alt | 0.031192 | 0.0179927 | 0.0310472 | 0.0320069 |
| B_common_reference | 0.028912 | 0.0162799 | 0.0287194 | 0.0298208 |
| Observed total | 0.0142178 | 0.0124176 | 0.014214 | 0.0143016 |

| B statistic | Global | H_lt50 | H_50_150 | H_ge150 |
|---|---|---|---|---|
| Signed mean K/day | 0.000388585 | 0.00123598 | 0.000498168 | 7.22863e-05 |
| Local variance (K/day)² | 0.000836542 | 0.000266588 | 0.000825595 | 0.000889491 |
| Regional-mean variance (K/day)² | 6.70601e-07 | 1.29598e-05 | 9.2135e-07 | 9.59367e-07 |
| Residual / observed variance | 4.13849 | 1.72897 | 4.08654 | 4.34906 |
| Equivalent flux RMS W/m² | 206.91 | 35.3017 | 147.876 | 312.999 |

Equivalent flux is calculated **cellwise** as rho*cp*(V_obs/A_obs)*R/86400 before
forming moments, not by multiplying group RMS by a mean H. Thus deep B's313 W/m²
is a fixed-layer equivalent scale, **not measured missing air–sea flux**.
Signed footprint heat rate rho*cp*V_obs*R/86400 equals A_obs times this flux; actual
interval durations produce the retained J accounting. This is dimensional and
algebraic consistency on supported overlap volume, not independent physical closure.
Residual variance ratios above100% are legitimate when terms covary; no independent
variance fractions or causal process allocation is asserted.

## Components, covariance and quadratic qualification

| Diagnosed component RMS K/day | Global | H_lt50 | H_50_150 | H_ge150 |
|---|---|---|---|---|
| raw_combined | 0.00443362 | 0.00818969 | 0.00488689 | 0.00261038 |
| annual_combined | 0.00289929 | 0.00447628 | 0.00314603 | 0.00202388 |
| gamma | 0.00135269 | 0.00325879 | 0.00149655 | 0.00063199 |
| advection | 0.0234768 | 0.00562127 | 0.0230007 | 0.0251071 |
| exchange | 0.00316291 | 0.000736979 | 0.00307533 | 0.00343677 |
| diffusion | 0.00426497 | 0.00311399 | 0.00416062 | 0.00456095 |
| incoming | 0.00380867 | 0.000873181 | 0.00379834 | 0.0039129 |
| radiation | 0.00127714 | 0.00248669 | 0.00143682 | 0.000572111 |

The approximate mean-advection term (0.023477 K/day RMS overall;0.025107 deep)
dominates the residual scale. In deep H, B residual RMS is11.43 times raw
atmospheric-heating RMS, versus2.00 in the restricted shallow subset. This does
not establish eleven times as much *physical missing forcing*: advection itself
is mapping-sensitive and state dependent. Full signed component/residual/observed
covariance matrices and covariance with midpoint temperature are retained.

Finite-interval products use average endpoint anomaly times each interval mean
tendency, in K²/day. They retain signed reinforcement/damping and exact algebraic
reassembly; they are not physical heat content, time-averaged variance production
or causal attribution. No residual forcing is fitted or treated as independent noise.

## Temporal, spatial and geographical findings

| Group | Adjacent B RMS | Three-gap B RMS | Adjacent observed RMS | Three-gap observed RMS |
|---|---|---|---|---|
| Global | 0.0289327 | 0.0210344 | 0.0142178 | 0.00595409 |
| H_lt50 | 0.0164017 | 0.0105389 | 0.0124176 | 0.0053867 |
| H_50_150 | 0.0287451 | 0.0208793 | 0.014214 | 0.00601922 |
| H_ge150 | 0.0298268 | 0.0217618 | 0.0143016 | 0.00580938 |

| Five-year block (59 intervals) | Global B RMS | Deep B RMS |
|---|---|---|
| 2004-01_2009-01 | 0.023596 | 0.0232387 |
| 2009-01_2014-01 | 0.0299569 | 0.032096 |
| 2014-01_2019-01 | 0.0325707 | 0.0331641 |

Longer averaging reduces residual RMS but leaves a large imbalance: deep B remains
0.021762 K/day. Differentiation noise is therefore not the only sensitivity under
these definitions, but unknown mapped-observation error covariance prevents a
quantitative separation of noise and physical mismatch. Apparent growth across
blocks is not established growth of a missing process or stationarity.

B residual RMS by basin is0.042908 North Atlantic,0.028551 North Pacific,
0.030194 South Atlantic and0.034094 Southern Indian K/day. Fully supported interior
RMS0.029417 remains large; boundary-adjacent RMS0.032965 concerns only55 footprints
and3.13% of that original group. Largest whole-support intervals occur in
March–April and April–May2016 (RMS0.036826/0.036787 K/day), with other large intervals
in2016–2017. Actual bounds and regional products are retained rather than assigning
these events to a unique process.

A separately matched2008–2013 comparison uses59 observed difference intervals and
59 model endpoints within the same physical window, on identical diagnostic
footprints and original spatial pairs. The measurements remain different: tendency
intervals are not instantaneous temperatures, and no pointwise time correlation
is claimed. At400–800 km, North Atlantic B residual/observed-tendency/B0/F0/D0
correlations are0.09766/0.18133/0.73991/0.74870/0.69728. Residual coherence is much
shorter; every original distance/direction bin and its actual pair count remain.
The first supported bin at or below0.5 correlation is reported as a *bin*, not
an invented fitted continuous correlation length.

The179-sample record provides2 Fourier bins beyond7 years,12 at1–7 years and75
subannual. Spectra show residual variability in resolved interannual as well as
subannual bands. The reused local slab gain with original gamma/H only describes
frequency overlap with deep response. Its large hypothetical filtered residual
variance is **not a predicted ocean variance**: residuals are state dependent,
correlated with represented terms and uncertain, not legitimate independent
stochastic inputs. No robust decadal/interdecadal inference from this record.

## Surface/subsurface sensitivities and reference offsets

Removing additional gamma changes global B→C RMS0.028933→0.028708, and adding
V04-A incoming gives B_D0.028280. Raw net radiation gives B_rad0.028979 rather
than reducing the residual. These limited changes do not identify a correct
closure or show feedback, subsurface variability or radiation is physically
unimportant; source coverage/representation and common-profile errors remain.
C retains embedded SST feedback; no gamma adjustment or radiation implementation.

On exactly59 original-source intervals, deep B RMS0.030585 becomes0.030044 with
the actual applied V04-B coarse incoming product; its incoming tendency differs
from the V04-A approximation by0.000531 K/day RMS. Those products and their
quadratures/coverage must not be silently equated or extended.

The common-calendar source sensitivity reduces global signed mean residual from
0.0003886 to0.0000307 K/day, but RMS remains0.028912 and the deep variance ratio
remains4.348. Reference offsets explain much of the signed mean, not the large
fluctuating imbalance. Primary means and all original references remain intact.

## Transport hypothesis: evidence versus attribution

B residual local-variance patterns correlate with original mean speed at0.62365
overall and0.61453 in deep H; correlations with fixed surface-proxy gradient
magnitude are0.46317/0.51366, and with qualified mapped layer-mean gradients
0.44131/0.49267. Gradient maps themselves correlate0.90288 on19,395 finite common
footprints. Source periods, vertical meaning, smoothing and finite-gradient
support differ; production heating still uses the original surface proxy.

These associations are partly mechanically expected because diagnosed mean
advection enters R. Along with maps they prioritize strong-current/front regimes
including North Atlantic western-boundary/extension regions, analogous North
Pacific features and Southern Ocean frontal bands, not a proven anomalous
geostrophic heat source. Mapping-dependent transport, fixed mean-flow/layer
representativeness and observation differentiation remain confounded.

## Scientific decision and minimum information for conditional V04-H

**Demonstrated within explicit approximations:** large supported intermediate/deep
anomaly-budget mismatches, persistence under the one longer-interval sensitivity
and all three five-year blocks, short residual spatial coherence relative to
model temperature, and weak sensitivity of the dominant mismatch to the tested
surface/subsurface alternatives. Exact native budgets and causal missing-process
amplitudes are **not** observationally identified. Severe boundary/shallow support
loss and material mapping errors prohibit unconditional spatial/global claims.

Anomalous geostrophic heat transport remains a **well-motivated conditional next
investigation**, not established measured heating and not authorized here. A
separately scoped V04-H would need aligned velocity/sea-level-derived geostrophic
anomalies, their fixed-layer representativeness and coverage/error metadata;
observed layer mean/anomaly gradients at genuinely supported resolution; matched
physical times, boundary tracer information and Argo spatial/temporal error
covariances. Prioritize resolved monthly-to-interannual (roughly3-month to5-year)
front/current regimes, with sensitivity to the documented mapping uncertainty.
Independent velocity information and better operator-compatible observation
constraints are needed before interpreting a residual as that mechanism.

No large velocity archive was acquired, no circulation or prognostic variable was
added, no empirical residual closure was fitted, and **V04-H/V05 were not started**.
Annual24/V02-R/F72 reference statuses are unchanged.

## Execution evidence, retention and verification

The source files use96-month storage chunks. The first scalar-month traversal
was interrupted before any completed source product; its log/archive and failed
initial process-filter assertion are preserved. Recovery changed traversal only
to bounded spatial tiles and reproduced the independent saved fields. A first
residual reassembly check incorrectly included intentionally unsupported cells;
recovery kept them missing and applied the same algebraic tolerance only on
complete support. Both failed logs and original phase sources remain; no prior
product, physical formula or acceptance tolerance was rewritten.

Pre-execution estimate was600–1800 seconds,2.5 GB peak memory and800 MB output.
Successful mapping/source/main analysis took26.899/67.179/212.051 seconds,
excluding analyst review, failed traversal and later supplementary/report/verification
work. A sampled analysis RSS was about2.19 GB, not a measured process peak.
**Retained output exceeded the800 MB engineering estimate**, about1.12 GB before
final figure/receipt archives. Preserve full-precision14-budget/component and
failed-attempt evidence; the preflight/configuration and dated overrun receipt
remain. This was not a user-imposed scientific acceptance limit and no physical
criterion was relaxed. Exact final storage is in the publication receipt.

Three publication figure families (initial renders retained separately):
[observed/residual geography](../runs/scientific_analysis/v04g_observed_heat_budget/figures_publication/figure_1.png),
[depth and component scales](../runs/scientific_analysis/v04g_observed_heat_budget/figures_publication/figure_2.png),
[structure and sensitivities](../runs/scientific_analysis/v04g_observed_heat_budget/figures_publication/figure_3.png).
Family3's spatial panel uses the matched59-sample comparison; full-record ACFs
and longer-interval sensitivities use their own explicitly stated counts.

[Retained products](../runs/scientific_analysis/v04g_observed_heat_budget/) include
full original footprint coordinates, masks, exact interval bounds, aligned
components/residuals, dimensional physical accounting, covariance matrices,
all pair bins/directions, spectra, actual60-month-source contrasts, mapping and
longer-interval sensitivities, conditional regime maps, failures and phase archives.
No full raw archive or earlier experiment is duplicated; generated products stay
ignored. [Implementation](../src/ssta_model/observed_budget_diagnosis.py),
[array kernels](../src/ssta_model/analysis/observed_heat_budget.py),
[thin command](../experiments/diagnose_v04g_observed_budget.py),
[focused tests](../tests/test_observed_heat_budget.py).

Exact predecessor document bytes are verified against Git at the original
`d3064450863e37f26c9782d8bd186f9944815a62` and published V04-F
`857309cbdfe137950e76641838ee6c194b260eae`, with explicit authorized current
AGENTS/provenance/state versions. Scientific-path mismatches and unknown document
hashes still fail; no original manifest or execution archive is rewritten. The
old V04-F verifier is not falsely described as accepting new maintained documents.
Globetest remains read-only. Final software/preservation outcomes and the exact
publication commit/storage are in the final receipts, with only intended tracked
paths published. Both maintained research records are updated.

```sh
# Completed products: read-only verification only, never rerun preparations.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  .venv/bin/python experiments/diagnose_v04g_observed_budget.py verify
```
