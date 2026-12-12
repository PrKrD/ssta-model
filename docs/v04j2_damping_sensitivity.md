# V04-J2 — Controlled surface damping sensitivity

**Scientific execution and numerical/software acceptance complete; no reference promotion.** V04-K is
postponed because earlier sensitivities mostly retained one uniform coefficient,
while V04-J linked radiation addition and explicit-damping removal. This experiment
isolates gamma relative to B0: J2-L=8 and J2-H=24 W/(m² K), each with a fresh
transport-free matched boundary control. B0 and its control are not rerun.

## Controlled definition and interpretation

[Configuration](../configs/v04j2_damping_sensitivity.toml) preserves annual24
reconstructed turbulent and anomalous Ekman forcing, zero incoming subsurface
anomaly, original fixed H/A/V, CNES/E3 mean transport, positive upward inflow,
kappa1000,rho1025,cp3990 and half-day CN/ABA,CFL0.25,CG rtol1e−14. Only gamma
changes. Each case/control starts exactly zero1February2008, advances60 actual
calendar intervals and retains61 endpoints through1February2013. No radiation,
forcing amplitude change, empirical map, fitted parameter or model-default change.

The prescribed map/PC representation remains fixed deliberately; its possible
SST-feedback overlap is not resolved by this conditional sensitivity. The
conservative paired equation remains
`V*dTdt = -sum(F_out*T_face) + B_up*T_base - B_down*T_cell`.
Fresh controls share the corresponding gamma and sources, retain diffusion but
omit advection/obduction. Their actual endpoints provide the original physical-time
boundary interpolation. Thus changing gamma also changes the external thermal
reservoir; this is part of the controlled model response, not an isolated interior
operator attribution.

## Exact coefficient provenance

Reuse [V03-G](v03g_surface_feedback.md), its exact retained321906537-byte feedback
source SHA256 fd7a8e2c9d8e77d1ce0311060c317de94cea56373f2287fdf1fcf5f6fa3d9489
and audited primary turbulent lag1 estimator
`-Cov[SST(t-lag),Q(t)]/Cov[SST(t-lag),SST(t)]`.
Positive lag means SST leads flux. April1979–October2026 response months have571
pairs for lags1/2/3 with individually centred paired segments. Original ocean,
complete record,all-month ice≤5%,SST SD≥0.1K and all-lag positive covariance/
correlation≥0.2 requirements are unchanged. Finite positive reliable primary
lag1 estimates outside±20° are pooled with spherical physical-area weights.
This exactly reproduces16.072239642825945 from303211cells and176.800672million
km². The retained source fingerprint and exact audited result are verified,
not re-estimated or fitted against Argo.

Original spatial unweightedp05/median/p95=6.39267/15.20481/25.82368. This supports
the prescribed8/24 bracket as empirical spatial context, **not a confidence
interval for the global mean** or an identified fixed-layer feedback. Original
basin/lag,detrending and ENSO sensitivities remain significant; positive reliable
support alone does not establish independence of SST-leading atmospheric forcing.
SST and fixed-layer temperature differ seasonally; their coefficients need not
be interchangeable. No optimal gamma will be interpolated from this bracket.

## Analytical diagnostics before integration

Surface rate is gamma/(rho cp H) in s−1; timescale is its reciprocal, reported in
days. Separately labelled effective local rate adds original supported paired
obduction lambda; neither calculation contains horizontal dynamics or external
boundaries. Unit initial anomalies decay as exp(−rate*time), with both temperature
signs relaxing toward zero. The same actual annual24 maps act on all574 original
standardized monthly PCs,January1979–October2026. A centred one-sided periodogram
of the retained total turbulent+Ekman tendency is multiplied by
`1/(rate²+(2*pi*frequency)²)`, with frequency in Hz. Fixed source variance and
response variance remain distinct. The regular monthly-index transform uses a
365.2425-day mean year, explicitly an approximation to unequal calendar spacing;
production uses actual calendar intervals. No intermediate states are invented.
The47.8-year finite monthly forcing sample and local stationary slab cannot
establish interdecadal coupled-model skill or forecast the coupled response.

## Preservation and execution

J publication and completion proofs,667 source fingerprints and exact retained
feedback-source bytes pass preflight. Pre-J2 maintained-document bytes are
archived; historical manifests remain unchanged. Production code is frozen and
phase-archived. The initial attempt failed on a missing output directory before
any state/interval; its log,start marker and exact code remain immutable in
preintegration_attempt. Added directory creation only; no integrated interval
repeated. Estimated four-trajectory/check runtime3000–6000s,peak memory3GB,
output cap7GB; no new acquisition. All original acceptance gates remain in force.

## Controlled temperature response

All quantities use original O02 physical-volume mapping, original common support
and area-weighted population local temporal statistics. Model samples are actual
month-end states, **not monthly mean observations**. Argo is the original monthly
mapped estimate on identical months/footprints; mapping/measurement and temporal
representativeness limitations remain. The saved observed EOF basis spans2008–2018;
it is distinct from this five-year self-EOF calculation. No observed target or
support was changed to improve a result.

| Record | Local variance K² | /Argo | Regional variance K² | Local lag1 | Regional lag1 | Pattern r | EOF1 fraction | Signed mean K |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Argo_A | 0.181189 | 100.00% | 0.00102579 | 0.57593 | 0.82694 | 1.00000 | 0.10424 | -0.035325 |
| J2-L | 0.060058 | 33.15% | 0.00086936 | 0.82742 | 0.94487 | 0.18636 | 0.29088 | +0.002178 |
| B0 | 0.042920 | 23.69% | 0.00059819 | 0.79354 | 0.92530 | 0.24293 | 0.28348 | +0.003166 |
| J2-H | 0.033841 | 18.68% | 0.00045506 | 0.76227 | 0.90869 | 0.27734 | 0.27371 | +0.003293 |
| J2-L_control | 0.092004 | 50.78% | 0.00091413 | 0.88320 | 0.94381 | 0.35201 | 0.37062 | +0.016069 |
| B_control | 0.060342 | 33.30% | 0.00067370 | 0.84586 | 0.92865 | 0.39204 | 0.28581 | +0.011359 |
| J2-H_control | 0.045429 | 25.07% | 0.00052353 | 0.81223 | 0.91439 | 0.41227 | 0.27701 | +0.008829 |

| Region/H group: local variance K² | Argo | J2-L | B0 | J2-H |
|---|---:|---:|---:|---:|
| H_lt50 | 0.179761 | 0.135918 | 0.090870 | 0.067778 |
| H_50_150 | 0.188979 | 0.069630 | 0.048689 | 0.037840 |
| H_ge150 | 0.159940 | 0.025271 | 0.021705 | 0.019060 |
| North Atlantic | 0.249427 | 0.093693 | 0.070531 | 0.056748 |
| North Pacific | 0.244066 | 0.123322 | 0.084015 | 0.064045 |
| South Atlantic | 0.206617 | 0.035292 | 0.026878 | 0.021896 |
| Southern Indian Ocean | 0.201085 | 0.034153 | 0.026514 | 0.021835 |
| Gulf_Stream | 0.508228 | 0.209503 | 0.162186 | 0.131874 |
| Extension | 0.912264 | 0.140814 | 0.115197 | 0.097927 |
| Kuroshio | 0.617673 | 0.067394 | 0.056767 | 0.048683 |
| Agulhas | 0.424188 | 0.052644 | 0.041652 | 0.035071 |

Lower damping raises global variance **39.93%**; stronger damping
lowers it **21.15%**. Deep-H variance rises only
**16.43%**,
reaching only **15.80%** of observed.
There is no aggregate full-model shallow overshoot at gamma8, but its shallow
control variance0.19246 exceeds Argo0.17976. Local overshoot and all original
geographical ratio maps are retained, not hidden by global aggregation.

Reduced damping increases local/regional persistence and EOF concentration;
stronger damping modestly reduces those excesses while worsening the variance
deficit. **Spatial coherence does not follow that persistence trend:** at
400–800km all four principal basins become slightly less coherent at gamma8
and more coherent at gamma24, while all remain substantially too coherent.
Stronger damping is therefore not a uniform spatial-structure improvement. This is the expected competing amplitude/memory response, not an
unqualified improvement at either endpoint. Primary pattern correlations likewise
favour stronger damping, not the larger-amplitude case. Signed area/time means
stay small; native extrema are retained below, without clipping or recentering.
Full monthly native signed-mean series quantify drift separately from centred
variance. The undamped complete-flux J1 drift is not reproduced by this bracket.

| Record | Absolute EOF1 K² | Observed five-mode projection K² | Five-EOF subspace mean squared cosine |
|---|---:|---:|---:|
| Argo_A | 0.018887 | 0.031875 | 1.00000 |
| J2-L | 0.017470 | 0.016027 | 0.21877 |
| B0 | 0.012167 | 0.010986 | 0.22860 |
| J2-H | 0.009263 | 0.008299 | 0.23070 |

Larger absolute EOF/projected energy does not prove correct patterns; lower
damping slightly worsens the five-mode subspace comparison. Complete spectra,
explained fractions, projection scores' autocorrelations and mode/sign matching
are retained. Native texture uses the existing neighbour/checker definitions,
separate from common-footprint spatial pair statistics; no new smoothness guard.

| Record | Native minimum K | Native maximum K |
|---|---:|---:|
| J2-L_control | -4.933304 | 3.547923 |
| J2-L | -3.198256 | 3.076751 |
| J2-H_control | -3.173889 | 2.965747 |
| J2-H | -2.409705 | 2.424324 |

| Robustness: local variance K² | Argo | J2-L | B0 | J2-H |
|---|---:|---:|---:|---:|
| calendar_removed | 0.163598 | 0.057165 | 0.040215 | 0.031293 |
| first_year_excluded | 0.181744 | 0.062335 | 0.045341 | 0.035936 |
| first_year_excluded_calendar_removed | 0.157698 | 0.058489 | 0.041763 | 0.032580 |
| interior | 0.189648 | 0.057753 | 0.041887 | 0.033339 |

The amplitude ordering survives calendar removal, first-year exclusion, both
combined and the original fully supported≥100km interior. This is not a primary
mask replacement. All principal-basin distance/direction, interior/boundary pair
statistics and twelve-lag local/regional correlations with actual pair counts
remain in the compact response products. The original spatial pair selections
are reused unchanged; no favourable distances or current regimes are selected.


### Spatial-coherence qualification and native texture

| Basin,400–800km pair correlation | Argo | J2-L | B0 | J2-H |
|---|---:|---:|---:|---:|
| North Atlantic | 0.46100 | 0.72903 | 0.73961 | 0.74540 |
| North Pacific | 0.47536 | 0.79543 | 0.80041 | 0.80180 |
| South Atlantic | 0.41431 | 0.79291 | 0.80358 | 0.81029 |
| Southern Indian Ocean | 0.33258 | 0.75720 | 0.76661 | 0.77379 |

North Atlantic400–800km zonal/meridional correlations are:

| Record | Zonal | Meridional |
|---|---:|---:|
| Argo_A | 0.50785 | 0.41543 |
| J2-L | 0.85664 | 0.63071 |
| B0 | 0.85726 | 0.64250 |
| J2-H | 0.85706 | 0.64894 |

| Native record | Normalized centred neighbour contrast | Mean monthly2×2checker RMS K |
|---|---:|---:|
| J2-L | 0.073780 | 0.003167 |
| J2-H | 0.076448 | 0.002298 |
| J2-L_control | 0.062366 | 0.002415 |
| J2-H_control | 0.071998 | 0.002076 |

Spatial correlation and native texture are distinct diagnostics; neither may be
inferred from temporal persistence. Longer-distance/directional responses are
not uniformly monotone, and no gamma fixes the original coherence excess.

## Actual signed physical budgets and finite response

Turbulent−1.76422066515e22J and Ekman+2.33767471948e22J are identical in all
four new integrations and B0. Prescribed incoming subsurface heat is exactly zero.
No radiation is added. Actual integrated signed contributions (J) are:

| Record | Surface damping | Paired relaxation | Horizontal advective flux | Divergence correction | Heat-content change | Artificial import | Artificial export |
|---|---:|---:|---:|---:|---:|---:|---:|
| J2-L_control | -2.271562e+21 | 0.000000e+00 | 0.000000e+00 | 0.000000e+00 | 3.462978e+21 | 0.000000e+00 | 0.000000e+00 |
| J2-L | 8.335906e+20 | -6.884312e+21 | 1.386630e+21 | -7.445842e+20 | 3.258649e+20 | -4.658882e+21 | -6.045512e+21 |
| J2-H_control | -4.651138e+21 | 0.000000e+00 | 0.000000e+00 | 0.000000e+00 | 1.083403e+21 | 0.000000e+00 | 0.000000e+00 |
| J2-H | -7.321019e+20 | -5.964190e+21 | 1.760372e+21 | -6.380118e+20 | 1.606087e+20 | -8.313788e+19 | -1.843510e+21 |

J2-L full-model damping contributes **positive signed heat**, despite positive
gamma: it warms negative anomalies sufficiently to outweigh cooling contributions.
Its quadratic damping allocation remains negative. Diffusion's global heat
integral is roundoff-scale, not a projected conservation adjustment. B0 signed
import/export are−1.0282e21/−2.9154e21J (authoritative V04-D/B ledgers). Changed
gamma materially changes the matched reservoir; the new imports are independently
reconstructed from its actual float64 endpoints. Negative import/export values
are signed anomaly heat, not negative absolute water energy. The full/control
contrast combines circulation, paired exchange and boundary pathways; it does
not isolate one of them.

Exact finite-response identities retain signed covariance, not variance addition:

`Var(J2-L)=0.042920130+0.003948844+(+0.013188625)=0.060057599 K²`.

`Var(J2-H)=0.042920130+0.001341796+(-0.010420516)=0.033841410 K²`.


The terms are B0 variance, difference variance and twice signed covariance.
Analogous basin/H/control identities and actual process allocations are retained.
Endpoint-midpoint quadratic allocations reassemble the finite-interval quadratic
change; they are **not independent causal contributions to temporal variance**.
Their actual split-stage quadrature mismatches and numerical residuals are kept,
not silently discarded. Both zero and temporal-mean references, physical-volume
and area weightings, and native/common support are retained.

## Local analytical interpretation and spatial-map feasibility

Surface-only memory lengthens as H/gamma. At H100m, timescales are about592,
295 and197days for8,16.07224,24. High frequencies have gain approximately1/omega
and weaker gamma sensitivity; low frequencies are preferentially amplified by
lower damping. The saved574-month forcing-conditioned spectra and gain/phase
curves demonstrate this without changing source variance. Paired obduction
shortens local memory on its original support and reduces the slab response.
The coupled ordering agrees with this local expectation, but quantitative gains
are smaller and spatially redistributed; local slabs omit advection, diffusion
and artificial boundaries, use a much longer stationary record and do not share
the zero-initialized five-year trajectory sampling. They are explanatory
sensitivities, not forecasts or additive process ablations. The deep full-model
response is markedly weaker than its control; that combined contrast does not
uniquely identify obduction versus circulation/boundary effects.

Reliable positive empirical feedback covers76.47%/77.96% of north/south active
native physical area. Supported area-weighted means are15.05254/16.70781, with
p05/median/p95=6.72012/14.49045/25.23867 north and7.37471/16.62042/26.27097 south.
These are domain-conditioned spatial distributions, not standard errors of the
uniform mean. All basin/H distributions, original lag1/2/3 and turbulent/net/
radiation target contrasts, detrended/ENSO variants and finite-support counts are
retained on explicitly identical primary-supported contrast cells. Alternative
negative values are retained; they are not made reliable merely by sharing primary
support. Original variants have different record lengths, per V03-G.

Only46470 of69193 southern supported computational blocks have complete reliable
positive native feedback coverage (northern counts retained likewise). Original
native area membership is used; partially covered blocks cannot become complete
coefficients by unreported renormalization. Aggregating gamma alone also does
not establish that a gamma–temperature product has the correct area/H response.
No missing values are filled, fallback selected, spatial map implemented or
trajectory added. Incomplete support and unverified SST-to-layer transfer mean a
spatial map is computationally possible but not presently an identified physical
closure or justified next priority. This assessment does not reject all possible
future geographically varying feedback formulations.

## Context, decision and exactly one next action

B1,F0,D0,D1,J1 remain contextual historical experiments with changed mechanisms or
forcing, not isolated damping contrasts. Their authoritative common-support
statistics are reused in V04-J's retained comparison: global local variances
0.053469,0.06072,0.066085,0.073237,0.258461K² respectively. Prescribed subsurface
and complete-flux cases have different physical/boundary conditioning. J2 does
not reopen the closed anomalous-geostrophic or complete-flux replay branches.

**Demonstrated sensitivity:** the uniform coefficient materially affects
amplitude and thermal memory, so prior absolute amplitudes are conditional on it.
**Adequacy:** the tested positive bracket does not overturn deficient deep
variance, excessive persistence/coherence or incomplete observed-pattern recovery.
Stronger damping trades less excess memory for still less amplitude; reduced
damping trades more amplitude for worse persistence/patterns. No uniform value
is selected, interpolated, optimized or promoted. Empirical spatial plausibility
is not global-mean uncertainty or validation of a fixed-layer feedback law.
Fixed forcing-map feedback overlap, unresolved ocean processes, surface-through-H
circulation approximations, boundary/support and observational uncertainty remain.
Five years cannot establish robust decadal/interdecadal skill.

**Exactly one recommended next action: proceed to the postponed V04-K assessment.**
The present bracket is informative and not demonstrably insufficient; another
uniform bracket or incomplete spatial SST-feedback map is not currently justified
as the next experiment. V04-K is **not executed here**. Retain annual24 as working
atmospheric reference,V02-R as accepted numerical/physical reference and original
CNES/E3 mean/fixed-H architecture. No J3,K,V05,stochastic generation or new acquisition.

## Final acceptance, preservation and publication

All608tests pass (11focused damping tests), original Starlette/httpx warning.
Ruff lint and373-file format checks pass. All16bounded checks pass unchanged.
Independent480case audits give maximum cellwise closure2.10942e−15K, damping
energy-integral relative error6.91644e−14, and independent matched-control import
relative error2.42048e−16. Full-precision states, actual increments/ledgers,
source fingerprints and exact execution archives are retained. The analysis
source version precedes removal of an unused plotting variable only; no physical
code or result changed. Three PNG/PDF figure families were visually inspected.
Production took3463.873s, within3000–6000s estimate; exact storage is in the local
completion receipt. No model interval was rerun and no acceptance gate weakened.

Exact pre-J2 and in-progress maintained-document bytes are archived. Historical
manifests, reports and receipts remain immutable; authorized live hashes are
accounted for explicitly in J2's own version ledger, not by modifying an older
seal. Globetest remains read-only. Final preservation verification and exact
normal Git publication outcome are bound in the ignored local completion receipt;
publication excludes raw/processed data,generated runs,caches,receipts and
credentials. No unrelated changes, force push,history rewrite,reset or stash.

[Retained products](../runs/scientific_analysis/v04j2_damping_sensitivity/),
[figure families](../runs/scientific_analysis/v04j2_damping_sensitivity/figures/).
