# Scientific provenance · fixed winter layer

[Current decisions](PROJECT_STATE.md) · [Experiment index](docs/experiment_index.md) ·
[Specification](docs/a14_model_specification.md) · [Historical originals](docs/archive/pre_e00/README.md)

**31 December 2026 amendment · [E06](docs/engineering/e06_closure.md).**
Extend E04g-6c to continuous inclusive subsets of both signed 574-month
score series (January 1979–October 2026). No refit or extrapolation. The
preceding label is bookkeeping, not a forcing or spin-up month. From zero
at the first month opening, advance each control with that month's heating;
interpolate its two endpoints for B0 inflow. Store month ends at the next
opening. Never splice zero-start runs. No change to H, damping, exchange,
solver policy, historical IDs or E05 precision. [Evidence](docs/engineering/e06_results.json).

**31 December 2026 amendment · [E05](docs/engineering/e05_storage.md).**
Supersedes E04's output proposal, not the physical or numerical policy.
Archive original completed fields in K at their physical instant. Fixed H (m),
active mask and area (m²) accompany the paired member. Retain all signed
monthly energy terms (J) from the solver, never recompute closure from
packed endpoints. Explicit routine/visual exports round once to nearest even
at 0.0001/0.01 K. The [measurements](docs/engineering/e05_results.json)
show why neither establishes weak sensitivity or exact threshold membership.
Checkpoints remain lossless, linked to exact software, forcing and binaries.
New preview caches include configuration and preparation code. Historical
seals and precision claims are not upgraded.

**31 December 2026 amendment · [E04g-6c](docs/engineering/e04g6c_closure.md).**
Owner-authorised adoption supersedes the earlier candidate-only decision for
**new Annual runs only**. D50 (C50 when strict Stream is unavailable) changes
the scaled CN solve to sparse Direct LU64 and the absolute-face CFL ceiling
to .50, not the 12 h ABA clock or the physical case. Retain the signed
Annual24 inputs, fixed geographic late-winter H, original damping, zero start,
paired exchange, zero subsurface input anomaly and matched RK-time control
interpolation. Positive heat input warms the layer. The base admission records
the reference settings; the execution policy records the effective overrides.
[Integrated checks](docs/engineering/e04g6c_results.json) compare like workloads,
not skill against observations. No migration of old runs, no approximate solve,
no relaxation of the scientific residuals or adoption of a new storage format.

[E04g-6b](docs/engineering/e04g6b_lightweight.md) (31 December 2026):
the experimental interactive path predicts area-scaled thermal increments,
not the full coupled update. SX1 seeds each forcing month with two
three-correction solves, then extrapolates the last two increments and
corrects once. This supersedes carrying plain fixed counts as the main
interactive candidates, not scientific acceptance. D50 remains the
temperature comparator. The March 2010 finite reference is a separate
one-month sensitivity check. All approximate paths miss strict physical
limits. The direct [measurements](docs/engineering/e04g6b_results.json)
exclude the misbound pilot grid; full histories and implementation
preimages remain local. No changes to forcing, fixed H or production.

[E04g-6a](docs/engineering/e04g6a_services.md) (31 December 2026):
explicit service selection is separate from the D50 numerical policy.
Scientific retains the original scalar heat budget and checks every
physical solve. Directional exchange uses scalar RK reductions, not
stored cell maps; equivalent within measured summation roundoff.
Interactive snapshots have no scientific audit claim. No source,
parameter or solver substitution in the physical model. Original
verification remains available; exact live document and implementation
preimages and the qualification tree are bound in the local receipt.

[E04g-5d](docs/engineering/e04g5d_decade.md) (31 December 2026):
the research calendar extends the authenticated Annual24 PC slice
through January 2018, preserving the original 60 intervals, fixed
maps, exact damping, zero initial state and each arm’s own control.
No repeated years, new calibration or production admission. The
paired decade and two mature seasonal windows support recommending
12 h/.50 D50, not replacing 12 h/.25 CG64. Daily Q6 changes reporting;
D24 again fails locally. Historical evidence and the six live document
preimages are retained with the local completion record.

[E04g-5c](docs/engineering/e04g5c_splitting.md) (30 December 2026):
the user supersedes the 18 h research recommendation in 5b. Retire
all such schedules for calendar alignment, common dates and simpler
factor reuse. Keep 6 h/.125 as a finite reference, historical 12 h/.25
as default, 12 h/.50 preferred pending qualification and daily .50
experimental. Controlled omission tests implicate transport across
heterogeneous obduction; they do not change the scientific equations.
The research compositions retain actual CN midpoint and RK ledgers
and check both clocks independently. Prior bytes and exact live hash
transitions are sealed locally. No new solver or adoption.

[E04g-5b](docs/engineering/e04g5b_cfl.md) (30 December 2026):
the authorised research driver alone varies the uniform absolute-face
target through 0.50 on the existing wet graph. It reuses float64 MC/RK2,
checks the actual ceiling independently and counts exceedances of 0.25.
Same-date V02 tests on Annual24 are a regression, not recovery of the
archived historical fields. The developed northern winter result rules
out adopting daily coupling. No scientific defaults, acceptance limits
or archival rules change. Local seals retain prior bytes and exact
transitions, including the shared step loop and audit interface.

[E04g-5a](docs/engineering/e04g5a_timestep.md) (30 December 2026):
the user authorised isolated clock and CFL screens, not adoption. Hold
historical γ, κ, support, Annual24 and physical guards fixed. Calendar
subdivision uses equal pieces; evaluation audits check actual durations
and rounded calendar labels, not the nominal ceiling. Separate E04f
fixed-bracket B0 from regenerated controls. Six hours is a finite
comparison, not truth. No change to production half-day/0.25, acceptance,
archival format or restart. Exact prior live bytes and digest transitions
are retained with the local E04g-5a evidence.

[E04g-4d](docs/engineering/e04g4d_full_precision.md) (30 December 2026):
user decision supersedes proposals for further reduced-precision computation.
Retain float64 for evolving states, stages, MC transport, physical inputs,
geometry, transformed matrices, factors, solutions, budgets, residuals,
reference and restart, alongside compact integer indexing. E04g-4b/c did
not show repeatable end-to-end benefit sufficient to justify implementation
complexity and numerical consequences here, not a general precision result.
Keep old trials unchanged. E05 concerns separately encoded archives only.
Stream + LU64 preserves the measured physical criteria, not CG rounding.
E04f remains the implementation anchor; no physical or default change.

[E04g-4c](docs/engineering/e04g4c_simd.md) (30 December 2026):
only isolated experiments may change the MC kernel arithmetic. Strict
admission, budgets, thermal control, CG and scientific limits remain.
New evaluation state files say accepted=0, experimental=1 and “not a
production history”; the monthly audit checks this distinction. Production
keeps accepted=1. For historical trials use their exact source and trial
records, not that attribute alone. No earlier file or manifest was changed.

[E04g-4b](docs/engineering/e04g4b_precision.md) (30 December 2026):
precision trials preserve original double inputs, geometry, residual
evaluation, physical ledgers and reporting. Separate policies for stored
slopes, limiter arithmetic, face values, reduced LU and rounded B outputs
are opt-in only. Single precision in the absolute solution produced
measurable drift; solving for an increment reduced it, while full residual
refinement restored the measured physical criteria. No change to scientific
thresholds, accepted history, archival precision, forcing or solver default.

[E04g-4a](docs/engineering/e04g4a_memory.md) (30 December 2026):
new native ABI and package identity, not a discretisation change. Compact
packed indices and earlier independent flux binning keep wet-pairs-v2,
fixed winter H, gamma 16.072239642825945 W m⁻² K⁻¹, MC/SSP-RK2, original
CG and full reporting. Weighted residual tails preserve the measured tie
order on the qualified host. Use the original build and inventory for
old histories; no rebinding or retention change.

[E04g-3](docs/engineering/e04g3_implicit_solver.md) (30 December 2026):
same fixed winter volume, historically configured damping, forcing, split
and calendar. Separate experimental solves may exceed the original limits;
each retained breach disqualifies reference acceptance. Independent signed
balances and matched controls remain mandatory. No change to production CG,
scientific evidence, or retention. Reproduce earlier runs with their
original package inventory; evaluation hooks change the fresh source identity.

[E04g-2](docs/engineering/e04g2_diagnostic_overhead.md) (30 December 2026):
same per-stage extrema and reduced-volume norms; shared exact refinement
sort, invariant gradient stencil and within-month forcing increments.
Daily detail is a distinct optional observation contract. Unsampled values
are null, not zero; a B-step residual is not a completed B0 observation.
No change to the physical model, tolerances, scientific thresholds or
retention. Use each original tree and pins for historical reproduction.

[E04g-1](docs/engineering/e04g1_numerical_fidelity.md) (30 December 2026) freezes candidate minus
native E04f, physical-duration endpoint weights, area and fixed-volume
energies, matched-control contrast and independent budget context.
February refinement is sensitivity, not truth. Neither the scientific
method nor the accepted history changed. Preserve the old execution
inventory: new analysis sources change fresh checkout identity only.

[E03c route and identity boundary](docs/engineering/e03c_repository_restructuring.md)
(29 December 2026): the maintained pair shares numerical definitions with
historical callers, not their execution identities. Use the original revision
and seals for reproduction. No method, parameter or input was superseded.

**29 December 2026 · [E03d](docs/engineering/e03d_representative_scale_qualification.md).**
Supersedes only the real preflight limitation for the bounded headless pair.
The original V04-B comparison uses identical primary control endpoints for
both B0 step sizes; February 2008 alone was refined here. The original
V01-G diagnostic sites and scopes are used without its initial anomaly.
Corrected wet-pairs-v2 execution is neither a replay of core-only-v1 nor
new evidence of historical skill. No A14 reference, parameter or data change.

**29 December 2026 · [E04a](docs/engineering/e04a_history_verification.md).**
Owner-authorized timing amendment for new trusted local headless runs only:
v3 binds the full identity by digest. Active dependencies remain checked;
inactive damage can surface only at reuse or full verification. Verify
before later scientific use. Preserve original v2 bytes, source identities
and seals. No scientific method, input, threshold or sampling change.

**29 December 2026 · [E04b](docs/engineering/e04b_execution_identity_efficiency.md).**
Owner-authorized timing amendment: on new local headless runs, already
loaded source, resident inputs and the shared manifest need not be
reauthenticated at every commit. Full restart and final checks remain.
February refinement still authenticates the native velocity product on
reopen. No change to physical or numerical criteria, data or sampling.

**29 December 2026 · [E04c](docs/engineering/e04c_monitoring_and_diagnostics.md).**
The two transport observers now consume the advancement trace before the
next RHS. They are not independent reconstructions. Direct replay, cell
closure, independent control imports, thermal residuals and signed physical
audits remain. Fixed stencil support is runner-local. Same sampling, method,
inputs and acceptance limits; new source identity, no historical resealing.

**30 December 2026 · [E04f](docs/engineering/e04f_integrated_qualification.md).**
The fixed February 2008–January 2009 qualification is now the engineering
reference for full-precision comparisons. No change to parameters, physics,
forcing, monitoring or acceptance. The January bracket precedes zero
initialization; 1 February 2009 is an endpoint, not another integration.
This is not spun up or a replacement for A14. Preserve both Git references,
original histories, builds and the separate annual execution identity.

**30 December 2026 · [E04e](docs/engineering/e04e_thermal_optimisation.md).**
The native build now includes ordered physical diffusion and cap transfers.
The CSR system, CN factors, physical ledger, line solver, area percentiles
and thresholds are unchanged. Rejected alternative solves are not a change
to the model. Preserve E04d and older builds for their original evidence;
do not resume across identities.

**29 December 2026 · [E04d](docs/engineering/e04d_advection_optimisation.md).**
Implementation amendment only: native reconstruction now accumulates the
left tendency in the face loop, then the right. Compiled signed cell bins
are still separate from advancement and combined in the original order.
No change to the physical graph, donor, time quadrature, acceptance limits,
parameters, forcing or evidence cadence. Native source, ABI, wrapper and
binary identities changed; historical pins and products remain unmodified.

## Purpose

This is the sole current scientific methods and data-lineage reference.
Use it to trace a reported quantity from its input to its comparison. For
exact executed settings follow the named case, not the newest default.
The [A14 synthesis](docs/a14_scientific_synthesis.md) sets the interpretation
boundary; [A13](docs/a13_audit_register_closure.md) records what the independent
audit did and did not settle. E00 changes their navigation, not their findings.

The original global SST question motivates a test of how weather creates
anomalies, how circulation redistributes them and why some persist. In a
deep winter layer the same surface energy is diluted through more water,
and the same surface feedback relaxes the anomaly more slowly. A fixed
winter reservoir lets us isolate those effects without prescribing a
seasonally moving boundary. It cannot by construction demonstrate summer
isolation and winter re-emergence. A persistent signal can also result
from persistent forcing or loss of rapid variations. These explanations
are distinguishable in principle, not identified by a lag correlation.

### State and energy

Following [Czaja, 25 November 2026, Eq. 1 and notation](docs/notation.md),
z is upward, H positive downward as a thickness, θ potential temperature
at 0 dbar. Write Θ for the mean over −H to 0 and T for its anomaly.
An implementation name such as SST does not make T a skin temperature.
For area A and volume V = AH, anomalous heat is ρcₚVT joules, with constant
ρ = 1025 kg/m³ and cₚ = 3990 J/(kg K). Temperature differences in K and °C
have the same scale. The prognostic anomaly is neither an absolute
temperature nor full-depth ocean heat content. Salinity enters a diagnostic
conversion, not a prognostic equation.

The [state definition](docs/a14_model_specification.md#1-what-is-warm-f01)
distinguishes the background removed to formulate the evolution from the
climatology chosen later for scoring. For horizontal transport per width U,
upward import rate b⁺ and incoming anomaly T_b, the concentration equation is

$$
\partial_t T =
-\frac{\mathbf U}{H}\cdot\nabla_hT+
\frac{b^+}{H}(T_b-T)+
\frac{\nabla_h\cdot(\kappa H\nabla_h T)}{H}+
\frac{F'_{\rm turb}+Q'_{\rm Ek}-\gamma T}{\rho c_p H}.
$$

Every term is K/s. Downward heating is positive. Wind acting on a prescribed
gradient is written as equivalent heating, not another measured flux across
the surface. Background balance, layer-uniform advection and local properties
of departing water are closures. In particular a vertical average of a
velocity–temperature product is not generally the product of the averages.
Neither unresolved shear covariance nor an additive correction for it has
been measured here.

For the [conservative derivation and source errata](docs/a14_model_specification.md#2-from-heat-to-concentration--f17),
keep Eq. 8's heat flux divided by ρcₚH, form products before averaging in
Eqs. 12–14, and do not add Eq. 16's folded Ekman transport to explicit mean
transport. Expanding Eq. 17 gives a left-side drift −∇(κH)/H, a velocity.
Dropping the denominator or using only κ times a Laplacian for variable H
changes the model. These are dimensional and algebraic qualifications,
not changes to the notes.

## Geometry

### Constructing the heat reservoir

Use the [H reconstruction](docs/h_rebuild.md) and
[ERA5 transfer](docs/h_era5_candidate.md) with the
[input guide](data/README.md). De Boyer Montégut 2023
(mld_dr003_ref10m_v2023.nc, DOI 10.17882/91774) supplies 1° monthly
climatologies using a 0.03 kg/m³ density threshold relative to 10 m.
The release year is not the observation year. Preserve source ocean,
coverage and observation-count information. Select the maximum positive
finite valid depth at each source point. Twelve valid months are not
required. “Late winter” denotes the deepest climatological approximation,
not a constraint on the month of the maximum.

Take that maximum first. Interpolate periodically to ERA5 water using
positive valid ocean corners with renormalised bilinear weights. No
supported corner means missing, not nearest-neighbour fill. Poleward of
89.5° absolute latitude the flagged containing-cell exception applies to
eligible active points. The north and south surface H products named
era5_bilinear preserve original eligibility even where interpolation
creates additional finite values. [V04-M](docs/v04m_fixed_layer_depth_audit.md)
records the depth range and support checks. This procedure adds no measured
resolution and does not guarantee independent bathymetric consistency.
[V04-N](docs/v04n_fixed_layer_depth_sensitivity.md) changed the linked H
dependencies, not just heat capacity: containing-cell H widened the original
deep variance gap by 1.17% of that gap. This does not test seasonal physics.

### Which water counts?

Use the following [A14 support definitions](docs/a14_model_specification.md#4-support-and-sampling-index--f15)
throughout. N has 721 latitude rows before selection and longitudes 0 to
359.75°E. Classify full cells by land fraction rather than multiplying
their area by an ocean fraction. The January 1979 SST validity screen
survives even in zero-start experiments. There are 232,211 northern and
274,670 southern active native cells. Do not divide a core statistic by
all 506,881 cells.

| ID | Support and denominator | Limits / exact definition |
|---|---|---|
| N | ERA5 project 0.25° grid, decreasing latitude, cyclic 1440 longitudes, centre ≥20°N or ≤20°S; lsm < .5, positive finite H, all original 12 slopes finite, original initial validity. | [Mask](src/ssta_model/data/model_inputs.py), [runtime](src/ssta_model/data/runtime.py). Neither γ reliability nor perennial ice exclusion defines active water. |
| H | [Winter depth](docs/v04m_fixed_layer_depth_audit.md): de Boyer Montégut valid positive source-ocean monthly maximum **before** masked bilinear remapping. Native active north 10.2567–1221.185 m, south 21.1507–569.496 m. | Missing months excluded, not required to number twelve. No new bathymetry assertion. Containing-cell alternative is not adopted. |
| P | Two 141×720 parent arrays, nominal 0.5°, factor-two native grouping with clipped edges. A = sum active areas, V = sum AH, H_eff = V/A. | [Cache](src/ssta_model/data/preview_cache.py). Spherical A = R² Δλ (sin φN − sin φS), radians, R = 6371229 m. No filling dry pieces. |
| E3 | [Complete faces](docs/v01e_modern_circulation.md): all active children have complete faces and every outer face known. [Coverage](docs/v01g_expanded_cnes_transport.md) 211.389 million km² / active area = 92.630156%. | Coast closed; missing ocean not land. Unsupported active fringe retains thermal physics and diffusion, no advective update or paired exchange. |

No diffusive link crosses a dry or excluded tropical edge. A wet thermal
neighbour with insufficient velocity support can still exchange heat by
diffusion. Parent-mean depth is not a substitute for individual native
depths when constructing the observational integral. The area radius above
differs from the 6371000 m transport radius. Preserve both in reconstruction;
do not infer exact common geometry from similar-looking arrays.

## Atmosphere

### Pressure to applied heating

The [archived source identities](configs/m04_scientific_sources.json)
and [V03-B configuration](configs/v03b_expanded_seasonal_forcing.toml)
identify the MSLP and surface inputs. Historical paths in configurations
describe execution, not a request to consult an old checkout. The pressure
object beginning 2374cdda supplies msl; the surface object beginning
3fa99ca7 supplies avg_slhtf and avg_ishf (latent and sensible heat rates,
W/m²), avg_iews and avg_inss (east and north stresses, N/m²).
Use the selected training window, not all available years. Align month
labels, not identical timestamps. Different forecast hours and source
changes matter to interpretation even when every month joins.

For Jan 1979–Oct 2026, 574 ERA5 monthly labels, align 00 UTC pressure with
06 UTC surface by month. For each hemisphere use all longitudes 20–90°
including land. Subtract each calendar month's mean from MSLP in hPa, multiply
by √cos φ (exact poles zero). Diagonalize XXᵀ/(n−1); standardized time scores
Z = √(n−1) times retained orthonormal eigenvectors. No local scaling, trend
removal or day weighting. Keep historical orientation and ordering. V02-R
applies the original 12-mode slopes without the stored intercept; B/L use 24 per hemisphere, annual, no intercept.
For calendar anomalies Y of turbulent latent plus sensible rates or each stress,
β = ZᵀY/(n−1), prediction Zβ. Apply original scores without window recentering.
Do not rotate maps without the matching scores. Pressure explained variance
is not flux power or the variance of heating divided by thermal capacity.

The theoretical gradient is that of background fixed-layer potential
temperature, $\nabla_h\overline{\Theta}$. The [implemented approximation](docs/ekman_mean_gradient_forcing.md)
is $\nabla_h\overline{\Theta}\approx\nabla_h\overline{T}_{\rm SST}$.
Neither is the gradient of prognostic layer anomaly $T=\Theta'$.
For anomalous east/north stress (N m⁻²) and signed Coriolis parameter
$f$ (s⁻¹), transport per width (m² s⁻¹) and equivalent heating (W m⁻²) are

$$
\mathbf V'_{\rm Ek}=(\tau'_y,-\tau'_x)/(\rho f),\qquad
Q'_{\rm Ek}=-\rho c_p\,\mathbf V'_{\rm Ek}\cdot\nabla_h\overline{T}_{\rm SST}.
$$

With gradient in K m⁻¹, the local concentration tendency (K s⁻¹) is

$$
\frac{Q'_{\rm Ek}}{\rho c_p H}
=-\frac{\mathbf V'_{\rm Ek}}{H}\cdot\nabla_h\overline{T}_{\rm SST}.
$$

[Preparation](src/ssta_model/data/ekman_mean_gradient.py) equally weights
all twelve finite 1979–2025 ERA5 SST monthly climatologies. Use the
[centred five-wet-point gradient](src/ssta_model/physics/ekman_mean_gradient.py)
with cyclic longitude, no extrapolation at edges, gaps or poles. Restrict
the native stress transform to supported ocean at 10–85° absolute latitude
intersected with the thermal mask. Reject missing required rates. Unsupported
gradient contributions are omitted, not measured zeros. For a parent, sum
supported native $A_i Q'_i$ and divide by $\rho c_p\sum_{\rm active} A_i H_i$;
do not renormalize by supported area or multiply separately averaged fields.
Hold through the actual month. Mean Ekman transport in U advects T;
[anomalous advection of T is off](configs/v04b_prescribed_subsurface.toml).

A surface climatology need not capture gradients through the full winter
layer. [A07](docs/a07_air_sea_feedback.md) shows that surface and layer
anomalies differ seasonally; it did not test the accuracy of this background
gradient proxy.

No explicit radiation in B0. D uses realized anomalies; F72 projects realized
joint tendencies; J1 adds realized radiation and removes explicit damping.
None is a newly identified stochastic atmosphere.

The [original Annual12 characterization](docs/v03a_atmospheric_forcing_characterization.md)
and [historical loader](src/ssta_model/forcing/historical.py) explain the
supplied standardized predictors, ordered modes 1–12, and joint annual
slopes per original training standard deviation. Preserve hemispheric
domains: global regression maps from separate predictors must not be
summed. Check contiguous labels, order, scale and component signs before
multiplication. The [Annual24 preparation](docs/v03b2_expanded_annual_forcing.md)
uses separately verified hemispheric products; preserve the northern
verified_offline and southern verified_analysis distinction. Neither is
refitted inside the ocean loop. A failed seasonal alternative is not
authority for switching maps with the current month.

### What pressure misses

[A05](docs/a05_atmospheric_basis_and_truncation.md) finds 91.12% northern
and 92.94% southern pressure variance retained by 24 modes. On the common
observation grid, however, combined local tendency variance is only
18.271 of 43.955 (mK/day)² and retention of 1°–4° contrast is 22.02%.
The 50.81% flux-equivalent fraction answers a different question because
dividing by H changes spatial weights. Turbulent and wind contributions
covary; summing their separate variances would omit twice the covariance.

[V04-D](docs/v04d_unreconstructed_atmospheric_forcing.md) keeps realized
target anomalies instead of projecting them. [V04-E](docs/v04e_atmospheric_representation.md)
compresses joint tendencies directly; [F0](docs/v04f_f72_historical_forcing.md)
uses the realized F72 coordinates. Neither supplies a generator.
[A05b](docs/a05b_pressure_regularization.md) and
[A05c](docs/a05c_constrained_pressure_regularization.md) do not justify
adoption: held gain 4.8075 points missed five; constrained contrast gain
0.288 points over uniform ridge missed one. Failure of those screens
does not identify the best possible pressure predictor. Monthly means
also discard within-month covariance. Keep signed residual dependence,
held spatial contrast and temporal structure separate from fitted power.

## Feedback

The [surface preparation](docs/era5_comparison.md) uses ERA5 SST from
a longer January 1940–October 2026 object. Processed January 1979–October
2026 anomalies against the 1979–2025 monthly calendar serve surface
comparisons and legacy initialization. The twelve climatological means
also supply the background for wind heating. They do not measure a
fixed-layer horizontal gradient. For damping, trace SST, sea ice and
turbulent rates through [V03-G](docs/v03g_surface_feedback.md) and
[A07](docs/a07_air_sea_feedback.md). Preserve the SST input transition
near September 2007 and provisional ERA5T September–October 2026 labels.
No homogenization or stationarity guarantee follows from continuity.

Historical γ came from area averaging positive reliable lag-one
−Cov(Sₜ₋₁,Qₜ)/Cov(Sₜ₋₁,Sₜ), S observed SST, not T. Require complete
open-water fields, S sample SD ≥.1 K, positive denominator and r≥.2 across
lags 1–3 on common response times; see A07 for near-zero guard and selection.
Observed weather persistence, averaging and SST response confound the estimate.
If a flux includes −λS and one also subtracts γT, correlated cooling may
overlap. S is prescribed, however, so this is not two derivatives with
respect to T. Feeding a state-dependent net flux back and adding the same
feedback explicitly would count it twice. Preserve conditional interpretation
and the covariance of wind and turbulent heating.

Select the primary turbulent lag-one diagnostic from the supplied SST
damping product. Ice fraction must stay at or below 0.05 for the open-water
calibration screen. Pool 303,211 positive reliable extratropical ocean
cells by spherical area, not equal hemisphere weights. The independently
recovered 16.072239642825938 is consistent at roundoff with the
[configured scalar](configs/surface_damping.toml); do not replace the
stored value. Apply one positive γ on the active domain, not only where
it was estimated. The relaxation time ρcₚH/γ grows with depth, and a
negative anomaly is warmed towards zero.

Adding γ times observed SST to training flux and later subtracting a
model response is a hypothesis, not a sign correction. The test with
observed SST supplied at evaluation has extra information. Same-layer
blocked gain was only 0.95% (471.55 versus 476.08 W²/m⁴) and worsened on
Q90. [Radiative prediction](docs/v03f_radiative_forcing.md) failed the
combined held test. [J1](docs/v04j_complete_flux_replay.md) changed two
things together, adding realized radiation and setting explicit γ to
zero. Its excessive variability and weak pattern agreement reject it as
reference, not radiation as a physical process. [J2](docs/v04j2_damping_sensitivity.md)
brackets the historical value with 8 and 24 W m⁻² K⁻¹ under matched
forcing. Lower damping raises variance but worsens persistence; higher
damping reduces variance further. No recalibration follows.

## Circulation

The mean circulation uses original ERA5 **forecast mean-rate** turbulent stress components `avg_iews` (eastward, GRIB 235041) and `avg_inss` (northward, GRIB 235042), both N m⁻². Their recorded `moda` monthly mean-rate semantics mean **no division by 86,400 or by a calendar month's seconds**. These are not ERA5 MSLP-derived PC regressions, and stress is not reconstructed from mean winds.

Average the 564 months January 1979–December 2025 equally, not by days.
Use [direct mean preparation](docs/mean_circulation_preparation.md) and
[implementation](src/ssta_model/data/mean_circulation.py). With signed
f = 2Ω sin φ, Ω = 7.2921 × 10⁻⁵ s⁻¹, use the same stress rotation as
for anomalies. Mean V_Ek is a transport per width. Divide by H once for
velocity. Upward pumping is its spherical divergence, including latitude
variation of f and of zonal lengths. Supported derivative stencils are
narrower than the stress transformation. The historical time-varying
wind branch and its offline pumping diagnostic must not be imported
as a second mean flow or a varying bottom term.

### Current expanded scientific reference

[V01-G](docs/v01g_expanded_cnes_transport.md) implements the CNES-CLS22
branch used by [V02-R](docs/v02r_fixed_layer_baseline.md) and the B, D
and L transport runs. Use **supplied eastward and northward surface
geostrophic velocities** on the 0.125° grid, representing 1993–2012.
The 2003 label is not an instantaneous current. Mediterranean and Black
Sea gaps are not zeros; err_u/v metadata in m do not establish velocity
error bars.

[V01-E](docs/v01e_modern_circulation.md) documents strict periodic bilinear
interpolation to ERA5 water. The 0.0625° offset ordinarily gives four
corners. Require every positive-weight contributor, with no renormalization
or latitude extrapolation. This is not a conservative velocity remap.
The [E3 implementation](src/ssta_model/expanded_cnes_transport.py) extends
surface velocity uniformly through H, adds direct ERA5 mean Ekman transport
once, and sums signed native face transports. All active children must
have complete faces and every outer face must be known. Coverage and shared
face conservation do not validate the assumed depth mean.

### Historical geostrophic implementation

The [legacy baseline](docs/baseline_sst.md) used [Maximenko/Niiler MDT](docs/mean_circulation_preparation.md)
(`Maximenko_dyntopo.nc`, nominal 1992–2002, sparse epoch metadata).
The 0.5° grid spans approximately 66.5°S–77.5°N. [Preparation](src/ssta_model/data/mean_circulation.py)
converts MDOT from centimetres to metres, verifies and removes the duplicate
longitude endpoint, then differentiates with cyclic longitude. With
g = 9.81 m/s² and signed f, eastward velocity is −g/f times the northward
height gradient and northward velocity is +g/f times the eastward gradient.
Interpolate the resulting components strictly to ERA5 water. This derivation
did not generate the supplied CNES velocities.

### Transition and limitations

V01-E assessed CNES before V01-G made expanded transport an explicit
option. The later scientific reference does not change legacy defaults,
nor does either geostrophic source supply the reconstructed wind anomalies.

U = H v_geo + V_Ek is neither coeval nor an observed vertical integral.
[V04-H](docs/v04h_depth_dependent_circulation.md) constrained relative
shear, not absolute flow. [H2](docs/v04h2_coeval_surface_reference.md)
formed 180 monthly means from 5,479 regional DUACS dates; a common MDT
and epoch/processing differences limit independence. Large velocity
anomalies need not transport the appropriate temperature gradient.
[I and I2](docs/v04i2_anomalous_transport_representativeness.md) found
large conditional sources but worse residuals with augmentation.
[A08](docs/a08_transport_sampling.md) shows that sampling can even change
projection sign. Do not insert a geostrophic source or scale velocities
from residual magnitude alone.

## Exchange

### Water first, then heat

At constant volume the signed upward supply u equals div U. The notes'
Sᵤ = −u is positive downward. Import b⁺ = max(u,0) and export b⁻ =
max(−u,0) are rates in m/s, not two observed gross flows. At discrete
faces first take adjacent native H times velocity and average the products.
Use edge lengths with the correct latitude and orientation (southward
means negative northward). Sum native signed exterior transports onto
parent faces; internal shared contributions cancel. Do not multiply a
coarse speed by a new coarse thickness.

For outward F in m³/s, D = ΣF, B↑ = max(D,0), B↓ = max(−D,0).
[Paired exchange](src/ssta_model/physics/paired_exchange.py) uses these
same faces. Summing positive native rates instead would retain unresolved
counterflows. With face tracer q, the advective and bottom heat budget,
divided by ρcₚ, is V dT/dt = −ΣFq + B↑T_b − B↓T. The algorithm groups
−ΣFq + DT in advection and B↑(T_b−T) in thermal evolution. At one state
these sum exactly to the budget. At different split stages keep the signed
quadrature mismatch. Local water leaving below removes heat, but does
not independently cool the water that remains.

An open boundary instead takes incoming q from a thermal control at the
actual stage time, interpolating the arithmetic control face value between
monthly endpoints. Outgoing q is adjacent interior T. The control receives
no return signal. Closed physical coast, missing circulation and open
core edges therefore have different meanings. [V03-E](docs/v03e_transport_boundary_diagnosis.md)
found interface artifacts, yet fully supported interior variability
remains weak. A control contrast changes horizontal transport, bottom
exchange and boundary work together.

### What comes from below?

Zero in B0/D0/L0 means zero incoming **anomaly**, not zero inflow or water
at 0°C. [V04-A](docs/v04a_subsurface_anomaly_diagnosis.md) uses valid
adjacent vertical brackets at native H before mapping. Never extrapolate
below measured support. [B1](docs/v04b_prescribed_subsurface.md) and D1
apply the covered incoming-transport contribution, not an area-average
donor. The B1 source spans 60 months with 87.192711% original transport
coverage. Uncovered import contributes zero anomaly without renormalizing;
the sink uses all import. The source and target share Argo information.

[V04-O](docs/v04o_vertical_exchange_adequacy.md) verifies algebra, not
physical rates. At fixed rates [A09](docs/a09_donor_work.md) finds
exchange RMS falls from 0.00487379 to 0.00196585 K/day on 19,177 complete
positive-import footprints in 2004–18. This is not a measured gross
crossing flux. In the coupled experiment deep variance rose 77.40%
relative to B0 but closed only 12.15% of the original deep gap.
[History-only memory](docs/v04c_statistical_subsurface_memory.md) improved
one tendency error without passing covariance and structure requirements.
[Oleander eligibility](docs/v04o1_oleander_eligibility.md) found no target
hits under the frozen intersection. Neither establishes an independent
replacement closure.

## Numerics

### Discrete operators

Use the [executed algorithm](docs/a14_model_specification.md#6-executed-finite-volume-scheme)
for stage formulas, slope tests, cap handling and the full signed work
identity. The implementation separates [face support](src/ssta_model/physics/masked_advection.py),
[advection](src/ssta_model/physics/advection.py),
[thermal graph](src/ssta_model/physics/horizontal_diffusion.py)
and [coupling](src/ssta_model/core/higher_order_coupling.py).

- Across each wet native link, κ = 1000 m²/s multiplies harmonic H and
  face length divided by separation. Project opposing exchanges to parents.
  This mixes anomalies down-gradient and conserves pair heat, not each
  cell's variance. Do not add a vertical diffusivity. A fully active polar
  row shares one degree of freedom with summed mass, flux and area.
  Omit zero-distance zonal links and reject ambiguous partial caps.
- Divide each actual month into ceil(seconds/43200) equal pieces.
  Advance advection half, thermal full, advection half. Use equal advective
  substeps with maximum cell sum of absolute face transports times substep
  divided by volume ≤0.25. MUSCL with monotonized central slopes uses
  upwind reconstruction; turn the slope off at extrema or without eligible
  neighbours. SSPRK2 averages the starting value and a second Euler result.
  Check stage envelopes rather than clipping.
- Crank–Nicolson treats linear loss and graph mixing implicitly at midpoint.
  With diagonal volume M and loss matrix L, solve with M + δL/2 on the
  left, M − δL/2 on the old state and δ times the volume-scaled source.
  Conjugate-gradient relative tolerance is 1e−14. Solver convergence alone
  does not verify time accuracy or physical closure.

### Historical defects and diagnostics

[A02](docs/a02_dry_face_connectivity.md) identified reconstruction across
dry apertures despite core membership. [A02b](docs/a02b_muscl_connectivity_correction.md)
requires both directional wet pairs, independent of net flow. Preserve
core-only-v1 for historical identity, wet-pairs-v2 prospectively.
[A02c](docs/a02c_connectivity_trajectory_sensitivity.md) supersedes the
earlier uncertainty about accumulation **for B0 only**. Largest saved
difference 0.00849249 K at the Netherlands donor; no O02 footprint exceeded
1e−6 K. This does not explain the variance shortfall or prove equivalence
on arbitrary runs.

Separate water and heat closure from quadratic content Z = ΣVT²/2.
Use actual increments times midpoint T, retaining boundary, cut, divergence,
paired, projection and RK contributions. Internal centred residual is zero,
upwind loses |F|(ΔT)²/2 and limited reconstruction can have either sign.
Graph diffusion contributes −ΣG(ΔT)². Neither Z nor a work fraction is
centred area-weighted variance. Uniform tracers test consistency; the
[historical Paint Drops](docs/archive/pre_e00/model_data_and_process_provenance.md#114-regional-expansion-and-read-only-numerical-audit)
test transport, not measured ocean heating.

[A04a](docs/a04a_numerical_attenuation.md) used a synthetic wave of
**320 km wavelength** advected east at 0.1 m/s for 30 days (259.2 km
travelled). Without physical diffusion, the finite-volume comparison
retained 43.0% and 89.6% of initial spatial variance at 40 km and 20 km
grid spacing, respectively. Refining time alone at 40 km raised retention
only to 43.03%. This demonstrates scale-dependent numerical attenuation,
not its share of the historical observed variance deficit.

[A04b](docs/a04b_historical_numerical_attenuation.md)
found mean endpoint limiter removal magnitude 21.11% of diffusion work,
not of the observed deficit. [A04c](docs/a04c_regional_spatial_refinement.md)
did not recover the February 2009 Q90 contrast through the tested regional
refinement. Separately, [zero physical diffusion](docs/v03d_zero_diffusion.md)
raised local variance 7.90% over V03-B2 on 1979–84 endpoints and exposed
interface contrasts. This is not the M experiment. Retain κ as a reference
choice, not a local measurement. Time refinement cannot replace a spatial
test.

## Clocks

The [legacy baseline](docs/baseline_sst.md) used the January 1979 ERA5
surface anomaly on 1 February. Do not import it into the
[fresh V02-R recovery](docs/v02r_fixed_layer_baseline.md) or B0.
A failed V02 is not a completed baseline. V02-R has 60 intervals, 61
states. February forcing is held over February, and the completed state
is valid on 1 March. Stage evaluations are not independent samples and
the two advection halves plus one thermal step advance one physical
interval, not two. Retain actual month lengths, including leap days.
Use [integrated diagnostics](src/ssta_model/fixed_layer_baseline.py)
in J and K, dividing by elapsed days for K/day.

The [L configuration](configs/v04l_long_historical_reference.toml)
starts both trajectories from zero on 1 February 1979. December 2018
is the last forcing month; 1 January 2019 is the final boundary. Select
completed states, not the initial boundary, for 479 monthly values.
Its 348 prior months before M alter both the state and the reservoir.
A difference in variance contains twice the covariance with the increment;
it is not independent variance supplied by spin-up. A chronological
extension does not create pre-2004 mapped observations.

**29 December 2026 · [E02a-2 clarification](docs/engineering/e02a2_case_and_input_qualification.md).**
In historical L Argo spectra, `actual_endpoint_times` identifies the matching
model boundary, not the observation date. Processed RG midpoints and bounds
derive from source month labels. Prospective records retain both clocks;
no interpolation, averaging or change to the spectrum follows. For anomalous
Ekman gradient heating, omit only explicitly unsupported contributions;
missing required heating fails. The numerator sums supported area times
heating, while the thermal denominator retains the full active volume.

## Observations

### From profiles to a common footprint

[O01](docs/o01_argo_fixed_layer_observations.md) establishes overlap
geometry. [O01-T](docs/o01t_argo_potential_temperature.md) is the
qualified thermodynamic target. RG2019 gridded Argo temperature and
salinity provide 180 monthly maps from January 2004 through December 2018,
58 levels at 2.5–1975 dbar. Reconstruct means plus anomalies, conditionally
interpret temperature as in situ and practical salinity on PSS-78, use
GSW for potential temperature at 0 dbar **before** integration. Source
conventions are not independently certified; retain the flagged mapped
sub-freezing estimate. Conversion preserved support, with anomaly RMS
change 0.0002516 K and mean local variance change −0.09382%. Small
sensitivity does not certify the absolute convention.

Extend the shallowest valid value to the surface and integrate the
interpolated profile to each native H with valid depth support. Map model
to observation, not the reverse: combine by overlap volume, applying
the same physical weights to parent temperatures. Weight regional
statistics by active overlap **area** afterwards. Repeated parent values
or a mapped profile used in several intersections do not create independent
observations. See [evaluation code](src/ssta_model/statistical_evaluation.py)
and the [common operator](src/ssta_model/analysis/prescribed_subsurface_response.py).

| ID | Support and denominator | Limits / exact definition |
|---|---|---|
| O | [O01](docs/o01_argo_fixed_layer_observations.md), [O01-T](docs/o01t_argo_potential_temperature.md), [O02](docs/o02_statistical_evaluation.md): 1° mapped RG Argo, −65 to 80° coverage, 22,052 common footprints (7,273 N, 14,779 S), 191.618811 million km². | 83.967081% of active area. Native overlap can reach ±19.5° centres. Require all active contributions integrable throughout; retain partial E3 footprints. Fully E3 subset 20,203. |
| M | O, Feb 2008–Jan 2013 Argo A, population variance after local time centring. Supplied model climatologies versus RG 2004–18 calendar anomalies. | 60 completed states excluding zero. V02-R Feb 1979–Jan 1984 **not coeval**. Argo B Feb 2013–Jan 2018. |
| R | M subsets by effective H <50, 50–<150, ≥150 m; [front masks](src/ssta_model/analysis/long_reference.py) Gulf Stream 30–40N 80–60W, Extension 35–45N 60–40W, Kuroshio 30–45N 130–180E, Agulhas 50–30S 10–60E. | Renormalize area within selection; not numerical risk boxes. V03-E common masks: 18,598 fully supported ≥100 km from open faces vs 2,087 touching the support interface; native classes 6 vs 2/3/4 are distinct; G2's 18,513 cells are a different diagnostic. |
| S | A07 S vs layer on O 2004–18 own calendars; 18,789 open subset. Calibration uses separate ocean screen ice ≤.05 throughout, 303,211 positive reliable cells. | Local winter DJF north/JJA south, summer reversed. Do not extrapolate to ice or transfer calibration counts to O. |
| Q | [Q3](docs/v04q3_ecco_comparative_diagnosis.md) 48–56N 45–30W, 195 wet ECCO columns intersect 120 full-E3 O cells, 90 complete. Clip wet area, assume uniform mapped profile within overlap. | M dates but each product removes its own five-year calendar. B0 elapsed trapezoids: dense Feb 2008/09, 58 two-endpoint proxies. Not M endpoints. |
| T | [A12](docs/a12_low_frequency.md) O Jan 2004–Dec 2018, L completed endpoints vs monthly mapped estimates, local mean removed. | Equal month index, no primary detrend; aggregate to the selected scale, then average local powers after transforming each series. No mapping to pre-2004 observations. |

### Measurement limits

The observed SST-to-layer local variance ratio 1.724 and mean local
correlation 0.555 on matched support are not a universal conversion.
[A07](docs/a07_air_sea_feedback.md) gives winter correlation 0.641
versus summer 0.461. A joint twelve-valid-month H, bathymetry, ice,
gradient, interior and profile-density comparison remains absent.
[A06](docs/a06_observational_uncertainty.md) asks what error would
be required to close the Q departure amplitude gap: 0.566 K independent
noise SD is a requirement under that model, not an error estimate.
Correlated errors change the bound. Matching profile splits or independent
maps with error covariance would be needed for ocean-truth attribution.

## ECCO

The [feasibility study](docs/v04p_ecco_feasibility.md),
[frozen design](docs/v04q1_ecco_experimental_design.md) and
[363-object acquisition](docs/v04q2a_ecco_acquisition.md) precede
the [native budget](docs/v04q2b_ecco_reconstruction.md). ECCO is a
model-assisted comparator, not direct observations or another term in B0.
Keep native fractional and two staircase cuts and instantaneous thickness
including free surface. Its heat conversion is 1029 × 3994, not the B0
constant. For thickness h, arithmetic endpoint midpoint m, seconds τ,
heat convergence Qᵢ per area and volume convergence vᵢ per area, assign

$$
J_i=\tau\,[Q_i/(1029\times3994)-T_m v_i]/h_m.
$$

This follows from Δ(hT) = h_m ΔT + T_m Δh. Pair before mapping so a
uniform reference shift cancels. Include steps and exterior faces in
lateral transport, remove signed top from vertical for lower exchange,
book surface mass and heat once with nonshortwave and absorbed shortwave,
and assign zero volume to diffusion. Carry both residuals, not an invented
freshwater temperature. Subtract phase-total increment per phase second
times actual exposure, retaining the fitted sum minus cyclic endpoint
climate change as a calendar correction, not ocean work.

Work is anomaly midpoint times increment in K² per interval. Group before
splitting signs; anomalous Ekman belongs with ocean for B0 in this
comparison. [A10](docs/a10_ecco_pairing.md) demonstrates why raw
horizontal rankings can change with temperature reference. Preserve
[Q3](docs/v04q3_ecco_comparative_diagnosis.md) state comparisons, not
unqualified raw attribution. See [paired contract](docs/a14_model_specification.md#5-ecco-is-a-comparator-not-another-b0-term--f13)
for the full signed partition.

## Inference

### Three different denominators

[Common table](docs/v04k_model_adequacy.md) and [history pair](docs/v04l_long_historical_reference.md).
Feb 2008–Jan 2013, same 22,052 footprints, original supplied anomalies, 60
completed endpoints vs monthly mapped estimates. Centre each series in time,
no linear detrend. V is area mean of population temporal variances (K²);
R is temporal variance of the area mean. Ratios divide V by Argo A V or
take the square root of that quotient, **not** the mean of local SDs.
Lag one is the area mean of local monthly correlations.

| Case | V K² | V ratio | SD ratio | Lag one | R K² |
|---|---:|---:|---:|---:|---:|
| Argo_A | 0.181189 | 1.0000 | 1.0000 | 0.5759 | 0.00102579 |
| B0 | 0.042920 | 0.2369 | 0.4867 | 0.7935 | 0.00059819 |
| B_control | 0.060342 | 0.3330 | 0.5771 | 0.8459 | 0.00067370 |
| B1 | 0.053469 | 0.2951 | 0.5432 | 0.8104 | 0.00062029 |
| F0 | 0.060720 | 0.3351 | 0.5789 | 0.7635 | 0.00086496 |
| D0 | 0.066085 | 0.3647 | 0.6039 | 0.7398 | 0.00083084 |
| D1 | 0.073237 | 0.4042 | 0.6358 | 0.7473 | 0.00094485 |
| J1 | 0.258461 | 1.4265 | 1.1943 | 0.8419 | 0.02340906 |
| J2-L | 0.060058 | 0.3315 | 0.5757 | 0.8274 | 0.00086936 |
| J2-H | 0.033841 | 0.1868 | 0.4322 | 0.7623 | 0.00045506 |
| L0 | 0.044352 | 0.2448 | 0.4948 | 0.7965 | 0.00058939 |
| L_control | 0.062930 | 0.3473 | 0.5893 | 0.8487 | 0.00065047 |

B0 and B1 have Annual24 and respectively zero and prescribed mapped incoming
anomalies. D0 and D1 repeat that donor contrast with raw turbulent and wind
targets. F0 uses realized joint F72. J1 changes radiation and feedback together;
J2-L/H separately impose γ of 8/24. These start at zero in February 2008.
L0 and L_control instead have 348 prior months from February 1979. Each
transport-free control keeps its own forcing, damping and diffusion and feeds
the matched boundary; removing transport also removes paired exchange and
reservoir advection. No control is a pure geostrophic ablation.

On M the [V04-K comparison](docs/v04k_model_adequacy.md) shows that the
transport-free control is already too weak. The full package reduces local
variance further. North Atlantic 400–800 km area-product weighted pair
correlation is 0.740 versus 0.461 observed; spatial correlation of the
variance maps across O is only 0.243. Neither quantity measures time-matched
regional correlation. Deep M variance is 0.021705 versus 0.159940 K²;
[L0](docs/v04l_long_historical_reference.md) reaches 0.022883, closing
0.852% of that gap using unrounded values. Regional subsets overlap and
must not be added as causal fractions.

### Q · Why a box average is insufficient

[Spatial decomposition](docs/a03_spatial_temporal_variability.md) · [seasonal table](docs/v04q3_ecco_comparative_diagnosis.md).
Use the same months but the Q120 clipped area, B0 monthly proxy and each
product's own five-year monthly climate. For local anomalies x, subtract
the weighted box mean to get departures d. Since weighted d sums to zero,
V = R + D, where D is area mean temporal variance of d. D includes gradients,
not just eddies.

| Q120 K² | V | R | D |
|---|---:|---:|---:|
| Argo | .432469 | .094125 | .338343 |
| B0 proxy | .094083 | .075730 | .018353 |
| ECCO monthly | .161218 | .110589 | .050629 |

B0/Argo retains 80.46% of R but 5.42% of D (23.29% on the SD scale).
The departure gap accounts for 94.56% of the local gap **by identity, not
cause**. Pooled departure r = .069, MSE .345865 K²; 1 − MSE/D_observed =
−.022 against zero departures. Correcting amplitude alone cannot locate
anomalies. Q90 complete-only D retention is about .051; Q120 endpoints
give .060. DJF/MAM/JJA/SON local K² on Q120 are .122/.144/.078/.033 B0
vs .532/.291/.312/.594 Argo. No season fixes the mismatch. Separately,
S on O gives mean local SST–layer r .641 in winter and .461 in summer
([A07](docs/a07_air_sea_feedback.md)); even winter is not identity.

The [observed budget](docs/v04g_observed_heat_budget.md) spans 179
midpoint intervals. [G2](docs/v04g2_transport_representativeness.md)
shows why omitting evaluated advection can lower residual RMS without
demonstrating that the ocean lacks advection. Lifting a mapped mean
back to model cells changes gradients; a perfect-model check on smooth
fields is not an observational error bound.

### T · Memory is not power

Start with the volume-mapped 1° footprints, not native grid spectra.
For [A03](docs/a03_spatial_temporal_variability.md) coarser comparisons,
form area-weighted series within connected components of each 2°, 4° or
8° bin first. Connectivity requires a shared wet edge within the bin;
these scales are not wavelengths. At the selected scale normalize active
overlap areas to weights $w_i$ summing to one.

The [matched analysis](experiments/history_a12.py) uses supplied anomalies
(including Argo's 2004–18 monthly climatology), not a new common seasonal
fit. Remove each series' temporal mean. As in [V04-L](docs/v04l_long_historical_reference.md),
linear detrending is a separate sensitivity; calendar refits and joint
calendar/trend projections are not primary. For N equally indexed months
the [rectangular estimator](src/ssta_model/analysis/low_frequency.py)
takes each unscaled temporal DFT Z and assigns one-sided bin power
$P=m|Z|^2/N^2$ in K², with m = 2 except at DC and even-N Nyquist (1).
Exclude DC from bands; positive bins sum to population variance after
centring. Density divides bin power by 12/N cycles per year.

For processed series $T_i(t)$, let $\bar T(t)=\sum_i w_i T_i(t)$
and $d_i(t)=T_i(t)-\bar T(t)$. At each frequency:

$$
P_{\rm local}=\sum_i w_i P[T_i],\qquad
P_{\rm regional}=P[\bar T],\qquad
P_{\rm departure}=\sum_i w_i P[d_i].
$$

**Local** averages powers after squaring; **regional** averages series
(or complex amplitudes) before squaring. With fixed common support,
identical weights, linear preprocessing and normalization, the weighted
departure amplitude sums to zero. The cross term therefore vanishes:
$P_{\rm local}=P_{\rm regional}+P_{\rm departure}$ bin by bin.
Regional divided by nonzero local power measures the share surviving
spatial cancellation, not pairwise magnitude-squared coherence. The
table below reports **local** band powers for the [A12](docs/a12_low_frequency.md)
matched 2004–18 record. Correlation divides a covariance by SDs:
scaling a persistent sequence down leaves its normalized memory unchanged.
Loss of rapid variations can also increase lag correlation.

| T, 1° | Argo K² | L0 K² | L0/Argo variance | SD ratio |
|---|---:|---:|---:|---:|
| Faster than annual | .095583 | .008973 | .094 | .306 |
| 1–7 years inclusive | .069670 | .029020 | .417 | .645 |
| Longer than 7 years | .040709 | .013244 | .325 | .570 |

Slow power occupies .258 of L0 total .051237 vs .198 of Argo .205962 K²,
yet is smaller in absolute terms. [A03](docs/a03_spatial_temporal_variability.md)
finds fast deficits of .08661, .03758 and .02007 K² at 1°, 4° and 8°
after identical aggregation; the 8° slow gap remains .02192. Resolution
matters, but broad anomalies are missing too. The two slow bins represent
15 and 7.5 years. Deep control slow variance ratio 1.025 becomes 1.257
with joint detrending; a near match is not validation. Five slow bins in
479 model months add no observations.

[A11](docs/a11_finite_record.md) separates refitting and selection
from independent replication. The 3,125 ordered single-year resamples
represent just 126 multisets. Retain ranges as descriptive, not confidence
from thousands of independent years. Overlapping windows, product reuse
and repeated candidate selection preclude an untouched validation claim.

## Reference

Use the [B configuration](configs/v04b_prescribed_subsurface.toml) for
the structural comparison and L for prehistory. Neither is a calibrated
winner. Always record case and parent, quantity, unit, gradient and
anomaly references, depth, mask and denominator, dates and initial state,
forcing labels and valid times, observation operator, aggregation order,
fit, detrending, operator version and uncertainty.

[A01](docs/a01_historical_result_identity.md) and
[A01b](docs/a01b_case_selection_cache_correction.md) separate a prospective
case-selection/cache defect from unaffected historical scientific results.
Require explicit supported cases and verified cache identity. Never fall
back to another run or assume an existing cache is correct. F11 is distinct
from F10's changed numerical traces. The [case resolver](src/ssta_model/analysis/reference_cases.py)
can reconstruct an absent compact endpoint product only from authenticated
native files of the requested phase. A corrupt or contradictory product
fails; B_control is never B0. The [stage cache](src/ssta_model/analysis/reference_cache.py)
binds the whole transaction to its definition, ordered inputs and output
inventory. A partial set is not a cache hit.

The [original findings](docs/a01_findings.json) and
[closure ledger](docs/a13_closure.json) retain severity, evidence, residual
questions and ownership. This compact crosswalk follows the
[A13 decisions](docs/a13_audit_register_closure.md); answered does not mean
a proposed mechanism succeeded.

| Finding | Question | Disposition |
|---|---|---|
| F01 | Target identity | answered |
| F02 | Spatial deficit | answered |
| F03 | Benchmark uncertainty | limitation |
| F04 | Feedback identification | limitation |
| F05 | Forcing representation | partial |
| F06 | Transport residuals | limitation |
| F07 | Incoming water | limitation |
| F08 | Spatial attenuation | answered |
| F09 | Low-frequency information | limitation |
| F10 | Dry-face reconstruction | corrected |
| F11 | Case and cache identity | corrected |
| F12 | Temporal operators | limitation |
| F13 | ECCO reference partition | answered |
| F14 | Inference and selection | limitation |
| F15 | Support and geometry | partial |
| F16 | Stationarity and clocks | partial |
| F17 | Notes and units | answered |
| F18 | Polar metrics | deferred engineering |
| F19 | Portable reproduction | deferred engineering |
| F20 | Quadratic controls | answered |

## Future

Historical experiments, audit references, engineering equivalence benchmarks
and historical V04-R replay retain **γ = 16.072239642825945 W m⁻² K⁻¹**
except for explicit experimental overrides. **γ = 16 W m⁻² K⁻¹** is the
intended future V05 convention only. It has not been applied here.
Read the [roadmap](PROJECT_STATE.md#roadmap) for authority, the
[engineering handoff](docs/a14_engineering_handoff.md) for preservation
tests and the [research design](docs/a14_future_research_design.md) for
conditional proposals. Historical playback, numerical reproduction,
interactive exploration and headless integration require different labels.

Emulating Annual24, reproducing joint realized weather statistics and
identifying autonomous innovations are not interchangeable. Define the
target before testing a generator. Preserve cross-component dependence,
evaluate held spatial and temporal structure and address feedback within
training folds. A stationary generator does not establish a stationary
ocean. Four independent 250-year members with spin-up separate are
[A12 planning guidance](docs/a12_low_frequency.md), not a production
requirement. Long simulations could estimate model distributions under
assumptions; they cannot extend the observed record or establish decadal
forecast skill.

## Evidence

Follow the [experiment index](docs/experiment_index.md) to the report
and exact configuration. [A14's frozen ledger](docs/a14_index.json)
is a historical crosswalk. Reports describe what ran; source at a newer
commit does not prove execution. The [archive guide](docs/archive/pre_e00/README.md)
locates the complete dated history, including rejected branches, original
labels, file identities and amended decisions. Use the original commit
and path for a sealed document, never a compatibility page.

Apply the [retention policy](docs/scientific_data_retention_policy.md)
before reproduction. Tracked instructions and compact evidence are not
all inputs. Local ignored receipts and products need exact hash checks.
[M02](docs/m02_artifact_retirement.md) records 2,494 targeted retirements,
not permission to ignore missing outputs. [M03](docs/m03_external_scientific_archival.md)
records 3,990 external archival records and user-confirmed transfer, not
a fresh check of external storage. [M04](docs/m04_globetest_retirement.md)
records the 13-part, 23,544-item readback and source consolidation.
Consult the registry rather than accessing the retired sibling. Check
unexpected changes or absences as failures; distinguish compact evidence
verification from full rerun readiness. No data restoration or new
scientific execution accompanies this migration.

**31 December 2026 amendment · [M06](docs/m06_exact_duplicates.md).**
The owner's separate approval covered only M06a Scenario B exact local
copies. M06b retired 123,339 paths, not their content. Original timings,
decisions, seals and scientific conclusions stand. Preserve all 12,081
named donors, including installation files, and the local installation
backup. Use the [executed ledger](docs/archive/m06_retired.json.gz)
for exact recovery; a retired path is not a fully retained history.
No new exception for the existing E04g-6b Finder metadata mismatch.

**29 December 2026 · [E02a-3 execution contract](docs/engineering/e02a3_numerical_interface_safety.md).**
Scientific temperatures require exact grid shape and float64. Paired admission
checks the signed face graph against embedded incoming exchange and reduced
thermal operators. Pure advection bounds use only stage-available inflows,
not dummy outflows. No flux, parameter, connectivity policy or historical
interpretation changed.

**29 December 2026 · [E02a-4 publication contract](docs/engineering/e02a4_execution_and_restart.md).**
Prospective L/N journal acceptance requires scheduled membership, a passing
physical audit and a separate committed receipt digest. A state flag or a
candidate alone is not acceptance. Use original revisions and seals for
historical journals; no conversion or replacement. The portable two-month
synthetic case uses the frozen numerical settings, not the historical input
identity. No scientific result, parameter or integration rule changed.
