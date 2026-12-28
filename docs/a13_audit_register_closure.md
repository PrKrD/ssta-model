# A13 · Independent scientific audit register closure

29 December 2026 · **Outcome B** · Ready for synthesis with qualifications.
**Next: A14 — Integrated scientific synthesis and model specification.**
No follow-up investigation is indispensable to state what the evidence supports.
This is not acceptance of model adequacy, a replacement reference or permission
to start a generator. No later stage has begun.

## What was reviewed

The controlling source is SSTA_independent_audit.md, §§A–J and Appendices 1–3,
local SHA-256 `4d107860b125379d95809caaa34f25387af9c2859f026ed4f88c15900ad3ccde`.
The [frozen design](../configs/a13.toml) preceded disposition. We compared §C
line by line, including recommendations, against the [register](a01_findings.json)
and checked all 19 Git versions from A01 (00f50d8) through A12. No reassignment:
9 HIGH, 7 MEDIUM, 3 LOW, 1 OBSERVATION. Confidence qualifiers stand unchanged.
The [closure layer](a13_closure.json) joins by finding, not title. Its evidence,
missing evidence, historical effect, permissible wording and minimum action
apply together. [Full local join](../runs/a13/reconciliation.json) includes
previous rows, change commits and evidence hashes; [history](../runs/a13/history.json)
also records unchanged rows. An unresolved physical mechanism is not by itself
an unresolved audit decision.

**2 corrected, 6 answered, 7 accepted limitations, 3 partial, 2 deferred
engineering; 0 primary deferred science, blockers or supersessions.** Scientific
work remains conditional on future claims. Corrected means a prospective fix
with reach tested; answered means the bounded question has evidence even if
the answer is negative. Limitation identifies an inference boundary; partial
means a material proposed comparison is still absent. Ownership is not approval.

| ID | Question | Disposition | Decisive evidence | Minimum action and owner |
|---|---|---|---|---|
| F01 | Target identity | answered | Matched SST/layer variance ratio 1.724 and local r .555; winter r .641 vs summer .461, deep .575/.409. A07 §C answers the transfer question. | A14: Carry target labels into E contracts and replay. |
| F02 | Spatial deficit | answered | H1: Q120 proxy departure .018353 vs .338343 K², retention .05424, pooled r .069, skill vs zero −.022. Minimum omission gap share .9069 across Q120/Q90. | V05: Freeze scales, zero baseline and paired year evaluation before comparing generators. |
| F03 | Benchmark uncertainty | limitation | H5 bounds: .566 K independent departure noise or .446–.717 K arbitrary covariance for amplitude closure; .351 K lower local discrepancy scale. Vertical, calendar and complete support checks retain the deficit. | Research: Independent maps or matched split-float analyses with error covariance before ocean-truth attribution. |
| F04 | Feedback identification | limitation | Historical scalar 16.072239642825938 vs configured 16.072239642825945; 5/10/20-day controls, lag screens, blocked raw/adjusted flux and SST/layer contrasts. Adjusted minus observed SST term: flux MSE 404.39 vs raw prediction 473.06. | V05: Declare emulation vs autonomous forcing, review feedback within training folds; require identification for causal branch. |
| F05 | Forcing representation | partial | Annual24 captures 91–93% pressure but 41.57% combined tendency variance and 22.02% contrast. Held gain 4.8075 points below 5; constrained M4 gains .288 contrast points over uniform ridge. | V05: Explicitly restrict to Annual24 emulation or verify held weighted oracle, cross terms and signed residual dependence before span-repair claims. |
| F06 | Transport residuals | limitation | H4 paired projection −.030765 changes to +.05438 at 8°, r .03012; 179 mapped gaps and travelling-wave controls demonstrate sampling ambiguity. | Research: Constrain depth covariance and matched velocity/temperature sampling independently before process correction. |
| F07 | Incoming water | limitation | H4 fixed-rate exchange RMS falls 59.7%; mapped coverage 35.9/84.4/91.8% by H. Speed and exchange-time strata tested. B1 deep variance +77.40% closes 12.15% of gap. | Research: Test independent profiles, covariance and duration before proposing predictive inflow. |
| F08 | Spatial attenuation | answered | H3 ring 320 km/40 km retains 43.0% after 30 days, 43.03% time refinement vs 89.6% spatial. Historical endpoint MC removal 21.11% of diffusion magnitude. Q90 February 2009 matched gains −.120% to −.029%. | E02: Benchmark spatial signals, limiter work and time convergence separately before optimization. |
| F09 | Low-frequency information | limitation | Matched 180-month L0 retention .094/.417/.325 fast/inter/slow. Two slow bins vs five model-only and none at 60 months. Deep control 1.025→1.257 joint detrend. | Long runs: Re-estimate precision and spin-up under the chosen law; independent long observations for validation. |
| F10 | Dry-face reconstruction | corrected | Three northern pathways, 27/36 sampled trace changes. Wet-pairs-v2 directional aperture, C/NumPy and wall tests. B0 peak .00849249 K, four common footprints above 1e−8 K, none above 1e−6; Q3 roundoff. | E02: Lock both identities, wet-zero-flow tests, restart and backend parity; replay must identify original operator. |
| F11 | Case and cache identity | corrected | H0 B0 independently matches compact values exactly; control, L differences and Q endpoints reproduce. Missing-case fallback removed; phase, coordinates, membership, dependency and changed-cache tests. | E05: Preserve fail-closed routing, immutable source manifests and negative cache tests through interface changes. |
| F12 | Temporal operators | limitation | Q proxy/endpoint departure retention .0542/.0600. Uniform trapezoid .0542. Five-year iid lag-12 null about −.248. Fit vs fixed shifts recurrence. | E05: Expose distinct boundary, endpoint, proxy and observation clocks and calendar references in exported products. |
| F13 | ECCO reference partition | answered | H4 +10 K shift exposes raw horizontal sign dependence; paired heat/volume invariant. Local net +.002725→+.002753 K²/interval; horizontal ordering reverses. February 99.997% of paired bound. | A14: Carry paired convention, exposure and correction labels into claims and future diagnostics. |
| F14 | Inference and selection | limitation | 3125 singles/125 paired draws, 126/51 multisets. Refit singles retain .8 of empirical population variance. Iid five-year coverage .245. Disjoint RG rank-five overlap .060–.070. | V05: Freeze blocked training, lag buffers, nested selection, independent evaluation status and uncertainty checks. |
| F15 | Support and geometry | partial | O02 22052 footprints, A07 open subset 18789; G2 18513, only 3.13% boundary-adjacent area. Source maximum precedes interpolation; unsupported gradient contributions zero in active-area integral. | A14: Index mask denominators and boundaries; before broader attribution require full-wet contours, matched strata, gradient alternatives and depth support. |
| F16 | Stationarity and clocks | partial | 574 common ERA months; September 2007 SST transition. Early/late signed lag one 17.05/14.95 on own screens, open-only 17.08/15.05; fixed, detrended and moving-window sensitivities. | V05: Check source stationarity, regimes and calendar covariance on identical support and contiguous training blocks. |
| F17 | Notes and units | answered | Audit B and Appendix 2: flux divided by volumetric capacity times H; 100 W/m² for 29 days at 100 m gives .613 K. Variable-H drift and export cancellation retained in report errata. | A14: Carry dimensional equations and manufactured source and constant-tracer checks into the reference specification. |
| F18 | Polar metrics | deferred engineering | Appendix 1 Test 3 local quadratic limiting ratio 25/12. Area vs face radii 6371229/6371000 m imply .007189% same-angle area difference. Cap volume and heat conservation tested. | E02: Test integrated flux under refinement and polar-row exclusion before polar claims or metric changes; preserve separate equivalence baseline. |
| F19 | Portable reproduction | deferred engineering | A05 aligns signed pressure scores and reproduces maps. Weighted EOF extremum vs unweighted regression sign rules differ. M04 records retired paths; current authority corrected here. | E01: Inventory versions, path and sign contracts; E06 verify paired sign flips, axis mappings, portable fixtures and table provenance. |
| F20 | Quadratic controls | answered | Midpoint and upwind identities; 228 isolated half-day replays across two Februaries. Signed MC, stage remainder, diffusion, paired exchange and boundary/cut budgets close. | E02: Retain signed stage and boundary budgets in numerical equivalence tests. |

## Cross-checks and recommendations beyond the register

The following supplement §C, without creating or changing finding IDs. §D's
historical comparisons are conditional substitutions, not a single factorial
design. §F literature gives context, not independent validation of these runs.

* **H0/H3 — identity versus exposure (F10–11, F19–20).** A01 matched the
  actual selected arrays; the fallback was possible, not observed. A01b's
  fail-closed routing and cache validation stay in force even when replaying
  old numerics. A02 located cross-wall slope leakage, not heat passing through
  a closed flux face. A02b changed stencil eligibility, not the historical
  output. A02c's donor maximum and remapped differences have different
  support. A04a–c separately establish scale loss, signed numerical work and
  a small regional response, not a global recovery estimate. The two
  Appendix 1 manufactured 40/20/10 km patches were not reproduced exactly.
  The cap ratio is the audit's local example, not integrated error. For
  midpoint the internal quadratic residual vanishes; upwind removes
  |transport| × jump²/2. Limited reconstruction can have either sign.
  Include reservoirs, splitting and paired volume exchange before comparing
  volume-weighted half-square to anything else.
* **H1/H5 — comparison target (F01–03, F12, F15).** The prognostic anomaly
  is potential temperature over geographically varying, temporally fixed
  late-winter H, not global SST. Hold overlap, mask, weights, climatology,
  boundaries and time operator fixed. Spatially coherent regional means can
  survive while local departures and contrasts fail. H-volume mapping into
  footprints precedes area summaries. G2, O02, Q90/Q120 and open-water
  supports cannot be interchanged. A03's scale curves and zero baseline
  answer H1. A06's necessary error sizes are not estimates; independent
  white error cannot explain the full spectral structure. Appendix 3's
  error controls and A11's refits limit inference, not the existence of the
  mapped difference. H5 is bounded: retain ice exclusion, boundary treatment,
  source maximum before interpolation and mask denominators; neither complete
  twelve-month depth support nor gradient-only stress remapping sensitivity,
  bathymetric consistency or an independent error model is established.
* **E3/H4 — covariance and process attribution (F04, F06–07, F13).**
  On the original 60 common months, .019768 − .023165 = −.003397 K²
  interaction; covariance suffices even for linear physics. D1 closes
  21.9% overall, 12.4% deep and 107.4% shallow, not uniform improvement.
  Neither prescribed Argo nor multichange J1 isolates a causal driver.
  [Q3](v04q3_ecco_comparative_diagnosis.md) B0 atmospheric–Ekman covariance
  +.00472 exceeds grouped surface–ocean +.003629 K²; other cross-pairs sum
  to about −.001091. Preserve shared weather, not an inferred independent
  ocean source. A08's derivative and scale sensitivity, A09's fixed-rate
  donor contrasts and A10's paired ECCO partition concern different
  operators. Reference sensitivity invalidates unqualified component ranks,
  not reconstructed states. A11 refitting weakens even the net sign claim.
  H4 supports diagnosis, not a circulation change or residual forcing.
* **H2/J — missing distinction (F04–05, F16).** A05–c tested reconstruction,
  temporal score projections and regularization. I found no retained result
  for the exact held-field oracle Π = B(BᵀWB)⁺BᵀW with fold-trained fixed
  response maps. Do not equate explained pressure variance to heating or
  infer an irreducible fraction. For a span claim, verify weighted squared
  error = out-of-span plus in-span error to relative 1e−9; retain cross
  terms under changed depth metrics, distinguish channels from their sum
  and use contiguous constant-mask complex bands. The audit's >half in
  four of five folds criterion is **not scored**. H0, H1 and bounded H3
  are supported; J's broader repair condition is not established. A07
  supports conditional emulation only. Appendix 2's illustrative endpoint
  vs box power (1.234 vs .617 at 150 m, three cycles/year) is not a
  correction factor for actual monthly histories.
* **G/J — deferred design, not experiments.** Test two benchmarks separately:
  conditional historical emulation and mapped ocean adequacy. B Sₚ B* limits
  instantaneous forcing, not the rank of ocean memory. Keep joint signed
  hemisphere scores and cross-lags. Preserve N0 chronological and scalar
  transfer controls; N1 calendar joint IID (equal variance versus integrated
  power); N2 intact 3/6/12-month blocks without scoring across joins; N3
  stable regularized common dynamics only if justified. Require held-out
  joint residual evidence, not independent white fill. Fit transforms and
  selection inside buffered chronological folds, reserve a last block,
  compare trend, seasonal covariance, tails, phase and lags 1/2/3/6/12,
  pair variants with shared innovations and assess sustained spin-up
  relative to spread. Roughly 200 forcing draws and 10–20 short paired
  pilots are audit suggestions, not requirements. Separate parameter,
  structural and sampling uncertainty. Independent support could narrow
  the target; require resolved-scale numerical controls and independent
  flux evidence with held timing, structure, drift and coherence before
  proposing changed physics.
* **F09/F14 — absolute power versus concentration.** In [A12](a12_low_frequency.md)
  matched 2004–2018, L0 slow power .013244 vs RG .040709 K² despite
  shares .258 vs .198. Fast/interannual/slow SD ratios .306/.645/.570
  are not variance ratios. The only positive bins beyond seven years
  are 15 and 7.5 years. Five bins in 479 model months add no observations.
  Four independent members of 250 years each are provisional synthetic
  precision guidance, neither production approval nor a guarantee for a
  future forcing law. Neither decadal nor interdecadal skill is validated;
  the longer research objective remains open.

### Notes errata and examiner coverage

| Audit B / appendix | Interpretation retained, not an edit to the source |
|---|---|
| (8) | Positive downward anomalous heat flux gives Q′/(ρ cₚ H), K/s; 100 × 29 × 86400/(1025 × 3990 × 100) ≈ .613 K. Apply H once. |
| (13–14) | A local product before averaging is not the product of means; vertical shear covariance requires closure. Remove climatology consistently. Fixed volume requires paired replacement. Outgoing layer water cancels in concentration, not in heat transport. |
| (16–17) | Do not add background and linearized Ekman terms twice. H⁻¹∇·(κH∇T′) gives drift −∇(κH)/H on the left; a bare κ Laplacian requires constant κH or absorbed drift. |

Viva questions 1–12 in order map to F01; F17; F17/20; F04; F09;
F06; F14; F06; F03/13; F08/10/20; F05; F09. The ledger's wording
limits are part of each answer. No new material contradiction emerged.
The stale V04-O “latest” label is superseded, not erased. Preserve ERA5
input versus native grid terminology, paired map/score signs, orientation,
clock and path provenance; correcting a label is not a rerun.

## Readiness and preserved evidence

- **A.** No pre-synthesis blocker.
- **B.** A14 specification and E01 review; E02 benchmarks before changes.
- **C.** E06 acceptance, clock and historical identity contracts before V04-R.
- **D.** Replay and training, feedback, stationarity and target contracts before V05.
- **E.** Reassess spin-up, independence, precision and storage under selected law before long runs.
- **F.** Disclose all row limits at synthesis and dissertation.
- **G.** Optional independent physical attribution and broader coverage.

Specification items belong **in**, not before, A14. Claim gates apply only
to the stronger claims identified in each row. Engineering gates preserve
reference behavior; polar convergence is not a condition for unrelated work.
See the [approved roadmap](../PROJECT_STATE.md) for conditional E02–06
scope and independent acceptance. Retain γ = 16.072239642825945 W m⁻² K⁻¹
through historical replay, audits and equivalence; 16 is intended for V05 only.

Clean main matched live origin at A12 `661f2e407bb3548787c4e86aa6442f1b371b83ec`
(not a universal operator version); about 191 GiB free. A12 receipt
`ffa93baa830cf871aeb9bf1398faeb18e648dfa1255640d0bc478bccd74cbf05`
binds integrity, source, products and explicit predecessor transitions.
A01's predecessor field is not its publication. The [inventory](../runs/a13/inventory.json)
checks 21,328 identities including the inherited 21,261. M02 records
2,494 retirements; M03 pairs 3,990 manifest and journal relocations.
M04's retained receipt records 23,544 entries in 13 parts, not a live
archive test. Check absence only within this repository. Compact evidence
and declared inputs support review, not universal byte-for-byte regeneration;
[earlier retirement limits](historical_retirement.md) still apply. No retired
repository access, restoration, new integration or change to physics.

For reproduction use an isolated copy with original local inputs, matching
A12 Git history and fresh output location, not the sealed tree. With project
Python (assertions enabled) run experiments/a13.py freeze AUDIT then inventory
before applying the two maintained document amendments; run experiments/seal_a13.py
verify then experiments/a13.py reconcile. Stage only the eight named sources
after focused pytest and repository Ruff checks. The seal and complete modes
bind the index and subsequent clean live publication respectively. Generated
records stay in [runs/a13](../runs/a13/). The original live-main freeze and
publication checks are historical attestations, not repeatable offline:
compare saved identities instead. Focused controls cover register corruption,
retirement, case/cache routing, wet faces, diffusion, exchange, forcing and
quadratic work; an ocean regression would test unchanged science outside scope.

### Verification record

Both 21,328-input passes succeeded (112.31 and 111.14 seconds); only
state and provenance changed. The focused run passed 117 tests; the
opt-in retained A02 historical test was skipped by design (existing
A02b evidence, no historical rerun). One Starlette deprecation warning.
Ruff lint and formatting passed (577 files). These checks validate identity
and consistency, not the truth of scientific interpretations. In particular
A07's observed-SST comparison is not a forecast: the same-layer gain was
only .95% and Q90 −4.35%. The apparent gain cannot justify a feedback change.

```sh
.venv/bin/python -Bu -m pytest -q -rs -p no:cacheprovider tests/test_a13.py tests/test_artifact_retirement.py tests/test_reference_integrity.py tests/test_wet_faces.py tests/test_horizontal_diffusion.py tests/test_paired_exchange.py tests/test_expanded_annual_forcing.py tests/test_quadratic_temperature.py
.venv/bin/ruff check --no-cache .
.venv/bin/ruff format --check --no-cache .
```
