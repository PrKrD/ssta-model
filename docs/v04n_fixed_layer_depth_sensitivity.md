# V04-N — Controlled fixed winter mixed-layer depth sensitivity

**Completed, 26 December 2026.** The containing-cell alternative passes the
physical and numerical gates but does not repair the deep-layer variance
deficit. On the fixed original observation target and operator, it widens the
deep gap by **1.17% of the original gap**, rather than closing the predeclared
10%. Retain the bilinear production representation.

## Design and scope

This is one B0-matched pair, not a calibration. The reference is the existing
bilinear-H B0 and its matched no-transport control. The alternative uses the
original containing-cell native representation of the same de Boyer Montégut
winter depth. Both alternative branches start from exactly zero on 1 February
2008 and use the 60 original forcing months through January 2013. Model
endpoints on the first of the following month are paired with Argo by forcing
month, as in V04-B. They are not equated to monthly-mean model temperatures.

The [frozen configuration](../configs/v04n_fixed_layer_depth_sensitivity.toml)
specifies the unmodified half-day CN/ABA and MUSCL-MC/SSPRK2 transport,
CFL limit 0.25, and CG relative tolerance 10⁻¹⁴. Quarter-day checks were
predeclared at the first February and the following February for both
hemispheres and both branches. The B0 surface damping, diffusivity, fixed mean
circulation sources, Annual24 coefficient maps and PCs, atmospheric training
calendar, and zero incoming subsurface anomaly are unchanged. The alternative
full model receives its own continuous matched control boundary interpolated
at the original RK stage times. Existing production H was not replaced.

The primary materiality rule is descriptive, not a significance threshold:
closing at least 10% of the positive original deep area-weighted variance gap
by the model response alone, with the original target and observation operator
held fixed. The target-only, model evaluation operator, matched-pair, structure,
persistence, and full-versus-control results are reported separately.

## Offline dependency and preservation gate

The dependency audit passed at M04 publication commit
`96861f19f009a6b4642558e093a5ee2ab844d2c2` (local and remote identities
matched). All 20 M04 local source fingerprints, original B0 geometry and
Annual24 forcing identities, Argo temperature/salinity and pressure conversion,
the O01 volume operator, V04-L aggregate files, and pinned routes were
verified with Globetest absent and the USB disconnected. The current execution
paths have no retired repository dependency. Remaining references are source
provenance, restoration records, or historical replay and strict verification
paths. No dependency repair or broad refactor was necessary.

The [dependency receipt](../runs/scientific_analysis/v04n_fixed_layer_depth_sensitivity/dependency_audit_receipt.json)
and exact legacy-reference scan are retained with the run. The original M01
and M02 deliberate retirements are separate from the M03 and M04 USB archives.
Offline archive payloads were not reread or reported as freshly verified. No
archived data were restored. Original reference products are not regenerated;
local required records were hashed against their original scientific identities.

## Linked geometry and forcing

The alternative is applied on the native grid before conservative block
aggregation. Geostrophic layer transport changes with native H while the
original depth-integrated mean Ekman transport is retained; its layer velocity
changes as transport divided by the new H. The shared-face transport and
divergence, paired vertical exchange, absolute advective CFL rate, and
projected harmonic diffusion are rebuilt using the existing kernels.
The coarse active mask, E3 support, grid, area weights, mapping and original
polar policy are unchanged. Constant-tracer transport and diffusion invariants
were checked and containing-cell H, shared faces, divergence, obduction rate
and CFL rates were matched to the V04-M diagnostic maps before integration.

The coarsened turbulent and mean-gradient Ekman forcing maps are **energy
fluxes** (W m⁻² per dimensionless PC), not precomputed K/day fields. Retaining
them does not retain the old H conversion: both branches use the existing
stepper with their own volume and heat capacity. The independent budget check
reconstructs actual-calendar source energy and K/day, including the same polar
volume reduction. Positive outward volume and paired upward exchange retain
their established physical sign conventions.

## Alternative observation qualification

The original O01 native spherical overlap areas and footprint ordering are
retained. Pressure is dbar positive down; GSW pressure-to-depth and pt0 use the
qualified original historical ITS-90 and PSS78 interpretation, not a new
provider-level certification. Monthly absolute T and SP are reconstructed
before conversion. Native-H vertical trapezoids with the original shallow
extension are overlap-volume averaged; no layer is evaluated at effective H
as a shortcut, extrapolated downward, or renormalized over missing levels.
Each representation uses its own 15-year calendar climatology on complete
180-month support.

O01 common support denotes coverage through the full native H range and
finite source anomaly for every contributing profile/month. O01-T further
requires valid reconstructed T/SP/GSW on all positively weighted levels.
O02 is the actual original comparison population and row order. V04-M's
support feasibility labelled original O01 candidates; it did not substitute
for an O01-T rebuild or O02 qualification. The rebuilt original O01 and
O01-T support masks match their retained products exactly (22,052 cells
each here). The original O01-T anomalies reproduce to **1.78 × 10⁻¹⁴ K**
maximum absolute error, inside the existing 2 × 10⁻¹² K integration-scale
guard. The alternative qualifies 22,053 footprints, losing four and gaining
five. The primary paired study restricts to the **22,048** original O02
identities that also qualify under alternative H. The gained footprints are
retained in the 180-month product but not inserted into paired statistics.
Unsupported raw samples are not treated as zeros. The six V04-M sample
profiles are not bounds on the full product.

## Execution and reproduction

With the required local inputs, execute the explicit preparation and
production stages from the project root:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python experiments/run_v04n_fixed_depth_sensitivity.py prepare
.venv/bin/python experiments/run_v04n_fixed_depth_sensitivity.py production
```

Preparation is intentionally fresh and does not overwrite existing products.
Production uses one writer, a hash-bound frozen configuration and source set,
and contiguous verified case receipts. A complete uncommitted interrupted
case is audited before reuse; an incomplete one is preserved separately.
Accepted cases and existing reference experiments are never overwritten.
Internal `L0` and `L_control` labels in the V04-N run reuse the shared
audit conventions and denote only the V04-N pair in that output directory.
The initial storage budget reserved 5 GB of free main-drive space, allowed
6.5 GB incremental work, and conservatively estimated 3.5 GB peak memory.
Available space at the preparation gate was **224,349,487,104 bytes**.
The prior V04-B three-branch measurement (about 2,030 seconds, including
verification and output) informed a planning estimate of roughly 25–40
minutes for V04-N's two branches with their bounded refinements and receipt
checks. The preparation actually completed in **44.89 seconds**. Production
and analysis resource observations are reported separately from this estimate.

## Physical and numerical acceptance

All **240 monthly hemisphere/branch cases** and **eight quarter-day
refinements** passed. An independent pass verified the contiguous accepted
hash chain. Worst half-day versus quarter-day differences over the
predeclared scopes and shared endpoints were **0.000738 K** weighted RMS,
**0.004436 K** weighted p99 and **0.005337 K** local maximum, against
0.005, 0.01 and 0.05 K. The maximum accepted advective CFL was **0.232210**,
largest cellwise monthly budget closure error **2.22 × 10⁻¹⁵ K** and largest
independently reconstructed control-boundary import relative error
**1.91 × 10⁻¹⁶**. The largest accepted linear solve heat-equation residual
was **1.76 × 10⁻⁹ W m⁻²**. No numerical threshold was relaxed.

At unchanged active area the containing-cell layer volume changed from
9.076 to 9.089 × 10¹⁵ m³ north and 1.976 to 1.971 × 10¹⁶ m³ south.
Positive upward coarse exchange increased from **339.0 to 372.9 Sv** and
**587.4 to 713.5 Sv**, respectively. These are aggregate positive branches
of a signed paired net-face closure, not independent observations of oceanic
upwelling. The [linked diagnostic ledger](../runs/scientific_analysis/v04n_fixed_layer_depth_sensitivity/linked_support_and_volume.json)
also records the downward branches and surface/obduction relaxation extrema.

## Scientific result on identical footprints

Area-weighted means of local population variance (K²), 60 forcing months.
The observational targets each use their own 180-month climatology. The
case-specific model operator uses native-overlap volume; all contrasts in
this table use the same original-area weights and the same 22,048 rows.

| Original H group | Original Argo | Alternative Argo | B0 | N0 | B0 control | N0 control |
|---|---:|---:|---:|---:|---:|---:|
| All | 0.181201 | 0.181264 | 0.042923 | 0.041804 | 0.060346 | 0.060641 |
| Shallow | 0.179761 | 0.179780 | 0.090870 | 0.090845 | 0.120698 | 0.123781 |
| Intermediate | 0.188979 | 0.188962 | 0.048689 | 0.047700 | 0.065058 | 0.065379 |
| Deep | 0.159979 | 0.160266 | 0.021711 | 0.020115 | 0.040645 | 0.040556 |

Holding the evaluation operator fixed gives deep N0 variance **0.020094 K²**
and control variance **0.040524 K²**. Thus only **−0.001617 K²** of change
from B0 arises on the fixed model operator; changing model evaluation weights
adds about **+0.000021 K²**. Changing the target alone adds **0.000287 K²**
of deep observed variance. On matched targets the deep variance ratio falls
from **13.57% to 12.55%**, and the deep deficit grows by **0.001883 K²**.
The global matched ratio falls from **23.69% to 23.06%**. These are amplitude
ratios, not fractions of explained variance. Full-period target-only paired
RMS is **0.00614 K** globally, **0.00548 K** deep and **0.01679 K** in the
Gulf Stream box; local effects are not bounded by the six V04-M profiles.

| Original-deep full model / target | Variance ratio | Spatial variance-pattern r | Area mean local temporal r |
|---|---:|---:|---:|
| B0 / original | 0.13571 | 0.33638 | 0.30978 |
| N0 / original | 0.12573 | 0.28157 | 0.30678 |
| B0 / alternative | 0.13547 | 0.33575 | 0.30962 |
| N0 / alternative | 0.12551 | 0.28121 | 0.30664 |

The largest qualitative effect is not the change in observed target. In the
original deep class the matched transport-free comparison changes little,
while the full calculation loses considerably more variance. The exact
finite-window allocation of the full-model change from cumulative process
increments assigns **−0.000898 K²** to vertical exchange, **−0.000502 K²**
to horizontal advection, **−0.000183 K²** to surface damping and
**−0.000094 K²** to horizontal diffusion, partially offset by Ekman heating
(**+0.000081 K²**). The source is identically zero for incoming subsurface
temperature anomaly. This allocation closes the paired variance-change
identity; it is not an independent single-process perturbation and includes
changes in model volume mapping. The nearly unchanged fixed-operator deep
control, and the small operator-only correction, support a mainly
transport/exchange-linked deep response rather than a predominant
thermal-inertia or target effect.

The N0 loss is larger in common core (0.04210 → 0.04091 K²) than in the
mixed/unsupported fringe group (0.05348 → 0.05330 K²). It is particularly
visible at high current (0.04054 → 0.03670 K²), rapid obduction
(0.03575 → 0.03258 K²), and in the Gulf Stream (0.14258 → 0.13331 K²).
The northern and southern losses are both negative. The metrics retain
original and alternative classes and explicit transition strata; for
example 120 original-deep samples become intermediate and 98 go the
opposite way. These are descriptive geographical contrasts, not replicated
independent experiments.

### Persistence, spatial structure and frequency

Deep mean local lag-one correlation moves from **0.795 to 0.780**, toward
Argo (**0.511**) but still much too persistent. Its variance-pattern and
temporal agreement deteriorate slightly rather than improving in step with
persistence. Global leading EOF variance share remains near **28.4%** in
both model runs versus **10.4%** in either target. At 800–1,600 km in the
retained North Atlantic pairs the model correlation moves only **0.421 to
0.419**, versus Argo **0.233/0.232**. Overcoherence is not repaired.

Deep resolved local 1–7-year-band variance falls **0.01726 to 0.01580 K²**
(matched Argo about **0.0674–0.0676 K²**); subannual variance falls
**0.00445 to 0.00432 K²** (Argo **0.0925–0.0927 K²**). Only the frequencies
actually sampled in the nominal five-year record enter those bands; periods
longer than seven years have no bin. There is no inference of interdecadal
predictive skill. V04-L's longer initialization history closed only 0.852%
of its comparable original deep gap, not a basis for adding separate
effects from the two experiments. V04-M's offline exchange sensitivity was
real but did not by itself predict the sign or magnitude of the coupled
response. Neither history nor this interpolation alternative resolves the
deep variability deficit.

**Exactly one recommended next scientific action:** perform an offline
observational check of the present paired vertical-exchange closure in the
original deep and rapid-obduction regions, against independently
qualified, coeval upper-ocean transport and stratification evidence.
Prioritize support and uncertainty before any integration: the largest
negative allocation is tied to exchange, but this experiment does not
establish that the closure is biased or that weakening it would improve
the model. No further experiment is authorized or started here.

## Measured resources, figures and recorded evidence

Production wall time was **1,254.82 s** (1,253.53 s in the recorded
production loop), analysis **32.60 s**, and maximum production RSS
**3,031,859,200 bytes**. At numerical closeout, the retained run occupied
**1,809,618,750 logical bytes** and **1,842,761,728 allocated bytes**;
main-drive availability was **222,412,947,456 bytes**, well above the
5 GB reserve. Resource accounting is a measured observation, not an
estimate of unique APFS extents.

- [Amplitude and spectra (PDF)](../runs/scientific_analysis/v04n_fixed_layer_depth_sensitivity/analysis/figures_v2/amplitude_and_spectra.pdf)
  and [paired variance-change maps (PDF)](../runs/scientific_analysis/v04n_fixed_layer_depth_sensitivity/analysis/figures_v2/paired_variance_changes.pdf).
  Figure revision 2 changes only layout, line styles and map display limits;
  it uses the sealed comparison values.
- [Numerical acceptance](../runs/scientific_analysis/v04n_fixed_layer_depth_sensitivity/numerical_acceptance.json),
  [paired metrics](../runs/scientific_analysis/v04n_fixed_layer_depth_sensitivity/analysis/metrics.json)
  and [spatial-coherence comparisons](../runs/scientific_analysis/v04n_fixed_layer_depth_sensitivity/analysis/spatial_coherence.json).
- The full suite passed **634 Python tests**, **77 frontend tests**, Ruff
  lint and format, and Git integrity. The final preservation pass matched
  the same **3,727 exact local scientific records** as the initial baseline.
  Original runs, historical manifests and receipts remain unchanged. See the
  [preservation ledger](../runs/scientific_analysis/v04n_fixed_layer_depth_sensitivity/final_preservation_ledger.json)
  and [authorized source and document versions](archive/v04n_predecessor_versions.json).
- Re-run only the offline analysis with
  `.venv/bin/python experiments/analyze_v04n_fixed_depth_sensitivity.py`
  in an otherwise fresh analysis destination with the completed qualified
  pair available; it refuses to overwrite an existing analysis directory.
  The original frozen production sources are retained locally and all
  intended code, configuration and documentation are tracked separately
  from run arrays.

The [completion receipt](../runs/scientific_analysis/v04n_fixed_layer_depth_sensitivity/completion_receipt.json)
binds the evidence and verifies the published local and remote identities.
