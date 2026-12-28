# A05 — What pressure truncation removes from fixed-layer forcing

28 December 2026 · offline · no ocean trajectory or production change

## What the two 72-mode comparisons mean

**P72** extends the 24 pressure scores to 72 per hemisphere on the same
training sample. Only pressure is projected in a withheld month. **F72**
uses the two realized heating fields themselves to set coordinates in
a joint spatial basis. It is a useful compression benchmark, not another
48 pressure predictors. Neither quantity is an observation of atmosphere-only
forcing. In particular ERA5 turbulent exchange can respond to SST.

Started on clean main at `e055c814529e68a79696fae741fa0bb939d0c9a6`,
verified against remote main and [A04c](a04c_regional_spatial_refinement.md)
receipt SHA-256 `59410fad6c2c63bf22bcf823c8eeee8955ffd059a7307d4f9b0a9e331b666482`.
The [declaration](../runs/a05/declaration.json), SHA-256
`9c36eacbe02c46533de9ff225a63e4b53b18a0235bc1d40c2b7bd8e258f1946e`,
binds 7,019 identities including the 6,953 inherited records and
[design](../configs/a05.toml). The prior three maintained-document
transitions are explicit. The new [completion record](../runs/a05/completion.json)
records publication, current transitions and output hashes. Historical
versions remain intact.

### Availability and comparability

|Local evidence|Use and limit|
|---|---|
|Original ERA5 MSLP, Jan 1940–Oct 2026|Pa to hPa; use only the last 574 months matching responses. No extra predictor.|
|ERA5 surface rates Jan 1979–Oct 2026|Longest common interval. Downward latent + sensible and surface stresses on ocean. GRIB 235034/235033 W m⁻² and 235041/235042 N m⁻². Match by calendar month, not hour (surface stamps 06:00, pressure 00:00).|
|M04 consolidated monthly climates and pressure/response files|Exact raw bytes matched V03-B source hashes, saved turbulent and stress climates matched V04-E. No access to retired checkout. Legacy 12-mode regression slopes/intercepts are not Annual24.|
|V03-B pressure patterns, standardized scores, five fold designs; V03-B2 runtime maps|Full and training-only P24 identities. Original fold slope maps not required; refit by linear projection. Historical full calibration has **no independent period**.|
|V04-D original heating and B0 Annual24 sources|All 60 forcing labels Feb 2008–Jan 2013, no initial boundary duplicated. A01/A01b selection and A02–A02c transport corrections unchanged.|
|V04-E recommended patterns and historical coordinates; V04-F provider|Joint primary tendency norm, 72 modes per hemisphere. Use original coordinate time order and physical maps without recentering. Not a pressure forecast.|
|V02-R thermal geometry and preview mapping, native wet-gradient cache, O01/O02 and A03 masks|Fixed winter H, both hemispheres; 22,052 common footprints. L sensitivity Jan 2004–Dec 2018; B and L are in calibration. Q90 uses complete Q3 footprints. No full-footprint flux assigned to 30 clipped matches.|
|Radiation and missing submonthly fields|Not part of this target. Original raw radiation retired from local use; no restoration. V04-J net surface flux and observation-budget residuals are not interchangeable with these two channels.|

### From predictors to tendencies

[Pressure](../src/ssta_model/analysis/pressure_span.py) uses 0.25° ERA5
all longitudes, land included, 20–90° in each hemisphere. For training
months I, C removes each gridpoint's **training** calendar-month mean.
X=C(MSLP/100) diag(√cos φ), exact poles zero. No detrend, smoothing,
gridpoint standardization, season-specific regression or day weighting.
Diagonalize the training temporal Gram XᵢXᵢᵀ/(n−1) in descending order.
For eigenvectors U and eigenvalues Λ, standardized scores at all months
are X Xᵢᵀ U Λ⁻¹/√(n−1); training scores Z=√(n−1)U have sample SD one.
Align signs to stored first 24 scores (original largest absolute loading
positive); joint score/loading sign flips do not affect fits.

[Targets](../src/ssta_model/analysis/atmosphere_targets.py): training calendar
anomalies of turbulent sum A and stresses τx,τy. Native anomalous transport
M=(τy,−τx)/(1025 f) m²/s where wet and 10°≤|φ|≤85°. E=−ρcp M·∇Θ̄
using the authenticated fixed wet background gradient. Unsupported native
Ekman contribution zero by production definition, not an imputed stress;
missing required rates rejected. A and E positive warm the layer. The
original annual intercept-free fit uses common predictors for latent,
sensible, sum and both stresses. For any compatible target Y,
β=Zᵀ(CY)ᵢ/(n−1), fitted anomaly Z_all β; no climatology restored.
The fixed stress transform, active area averaging and fixed H scaling
commute with these linear fits. Numerical checks use the saved runtime
maps, not a newly selected historical model.

On each 0.5° parent, average native rates by active spherical area.
Apply Q=A+E as Q/(1025 × 3990 × H) K/s, times 86400 for K/day.
Use the actual shared polar volume projection before spatial statistics.
Explicit surface relaxation is −γT/(ρcpH), γ=16.072239642825945 W m⁻² K⁻¹,
not a fitted PC response; no explicit radiation, prognostic anomalous
Ekman advection, new damping, transport or assimilation. The previously
estimated background, fixed geometry and γ are **conditioned on** in
validation, not claimed independent physical estimates.

Joint F72 minimizes area-weighted squared errors of both K/day channels,
without local variance standardization. Historical dimensional coordinates
(K/day) multiply W m⁻² per coordinate-unit coefficients. Verified by
reprojecting original targets in the joint norm and through the V04-F
source path. Scores are not interchangeable with standardized pressure PCs.

## Reproduction and validation design

Recreated monthly pressure anomalies and climates, weighted patterns,
PCs and saved first 24 scores in every fold, including held projections.
Both full designs have rank **562 = 574 − 12** at the frozen eigenvalue
threshold 10⁻¹² of trace. A rank-562 fit would span *every* sample
series orthogonal to the 12 monthly indicators, including unrelated
calendar anomalies. Zero training residual there would not identify
predictability. Bound R at 72 per hemisphere for comparison with the
V04-E dimensional budget. Singular-value ratios σ₁/σ₂₄ = 6.11/7.95
north/south, σ₁/σ₇₂ = 22.16/29.82; standardized training designs have
condition number one. Minimum mean squared cosine between fold and
full spatial subspaces is .981/.987 at 24 and .962/.968 at 72;
overlapping training rows make this a stability diagnostic only.

|Pressure modes per hemisphere|6|12|24|36|48|72|
|---|---:|---:|---:|---:|---:|---:|
|North cumulative %|60.69|79.58|91.12|95.03|96.77|98.29|
|South cumulative %|64.52|82.53|92.94|96.08|97.52|98.75|

[Predictor ledger](../runs/a05/analysis/predictor.csv) includes increments,
block and seasonal scores. Annual24 pressure SSE skill ranged 81.8–94.1%
by season north, 91.4–94.0% south. In contrast its weighted east-neighbour
difference power was 40.1/58.5% (no seam pair); P72 60.0/76.8%.
Exploratory amplitude check on |target|≥15 hPa samples retained 95.1/93.0%
of squared amplitude at 24 and 99.1/98.8% at 72, not an event hit rate.
Pressure archives retain mean squared error maps by rank; zero-weight poles
do not enter scores. The high broad-scale fraction is not heating skill.

Reproduced original heating against V04-D and reconstructed turbulent,
Ekman, sum and H conversion through historical providers at every B
date. Full-record pressure OLS versus saved component coefficients
maximum difference 4.55e−13 north, 2.63e−13 south W m⁻² per standardized
score. Checked O02 mapped P24 against all A04b applied fields (3e−14
absolute, 2e−12 relative in K/day). No new fitted approximation was
substituted for Annual24. The 1979–2025 fixed mean-gradient definition,
wet support and calendar treatment are inherited. The native active
mask includes 40,093/4,253 locations without an applied Ekman response;
those zero contributions are included consistently.

### What the residual means

For a fixed hemisphere and full calibration, nested intercept-free OLS
on identical rows gives projection Pₖ. Then

    Y − P₂₄Y = (P₇₂ − P₂₄)Y + (I − P₇₂)Y.

The terms are orthogonal in the fitted sample since P₂₄P₇₂=P₂₄.
They have zero temporal mean here; area-weighted sums of cellwise
variances therefore add. Checked all three channels and groups. This
does not generally hold after band filtering, temporal subsetting,
mixing hemispheres into a regional mean, evaluating held samples or
using F72. Keep twice the signed covariance. P72 residual means
**outside this fitted span**, not outside all pressure information,
irreducible noise or an exogenous perturbation.

[Blocked skill](../runs/a05/analysis/validation.csv) uses contiguous withheld
blocks 1979–88, 1989–98, 1999–2008, 2009–17, 2018–Oct 2026 (120,
120,120,108,106 months). Each complement independently sets calendar
means, spatial pressure eigenvectors, score scaling and response slopes.
C_train annihilates any common monthly reference, so applying it to
full-calendar anomalies or both sides of their Gram is algebraically
equivalent to starting with raw data. No held pressure enters training
eigenvectors. Sign alignment has no effect on fitted values. The test
uses concurrent withheld pressure, never withheld heating as predictor.
Future years can enter the training complement; this is blocked
generalization, not real-time forecasting. Fixed physical inputs constrain
independence. Fold training samples overlap and effective size is less
than the nominal monthly count.

Skill = 1 − pooled area-weighted SSE / corresponding sum of squared
training-climate anomalies. No recentering of held errors. Fold index
5 is pooled; thermal rows contain test sums only. Report separately the
pressure designs' overlapping training skill and full-calibration power.

|Modes|Combined training %|Combined held %|Turbulent held %|Ekman held %|
|---|---:|---:|---:|---:|
|6|17.69|13.77|9.01|26.49|
|12|30.06|24.31|17.10|42.57|
|24|42.51|33.72|25.41|57.34|
|36|49.02|37.52|29.19|63.48|
|48|52.87|38.59|30.06|66.88|
|72|58.43|38.52|29.63|71.72|

Combined P72−P24 gains by block: +5.71, +4.80, +3.67, +5.35,
+4.43 percentage points; pooled +4.81, north +4.25, south +5.47.
Deleting one test block at a time gives +4.57 to +5.08 points
(no refit). The 5-point gate is close and sample sensitive. Training
gains overstate transfer. From 48 to 72, Ekman improves but turbulent
and combined skill decline slightly. Q90 turbulent skill drops from
58.08 to 57.81% even as combined rises 70.89→72.78%. Held prediction
second moment / target is 40.96→57.09%, while the prediction–error
cross moment / target becomes −3.62→−9.28%; do not call the power
increase explained variance.

**Supplementary blocked scale check** (not a decision gate):
[code](../experiments/contrast_a05.py) and [ledger](../runs/a05/held_scale.csv).
Replace squared error and target second moments by their 1° minus
4° nested differences, pooling by block length. O02 contrast skill
**falls 12.02→8.84%** (2°–4° 13.73→11.12%). Fast-band local skill
rises 37.77→43.46%, but fast contrast skill falls 14.71→11.09%.
Each spectrum is computed inside one contiguous held block. Regional
contrast skill changes differ: Gulf Stream 13.67→16.50%, extension
22.15→22.35%, Kuroshio 6.09→0.68%, Agulhas 9.84→5.12%, interior
11.19→6.67%, deep 24.55→21.84%, Q90 42.09→43.27%. Increased fitted
contrast does not ensure better prediction of its spatial pattern.

## What is missing on the common ocean support?

[Channel moments](../runs/a05/analysis/channels.csv) are area means of
local population moments on O02, not moments of a single ocean mean.
Units (mK/day)² except correlation (covariance divided by the product of
pooled SDs). Total = A + E + **twice** the signed covariance, checked
against the variance of the applied sum.

|Field|Turbulent|Ekman|Cov|Correlation|Total|% target total|
|---|---:|---:|---:|---:|---:|---:|
|Original|34.393|7.812|+.875|.053|43.955|100|
|Annual24|11.669|4.872|+.865|.115|18.271|41.57|
|P72|17.190|6.252|+.696|.067|24.835|56.50|
|Added pressure modes|5.522|1.380|−.169|−.061|6.564|14.93|
|P72 residual|17.203|1.560|+.179|.034|19.120|43.50|
|Joint F72|28.067|6.623|+.766|.056|36.222|82.41|

Annual24 retains **33.93% turbulent and 62.37% Ekman**, P72
49.98% and 80.03%, F72 81.61% and 84.77%. The added modes partially
compensate one another. They account for only 6.564 of the missing
25.684; **74.4% of the original residual remains**, mostly turbulent.
Even the sign matters regionally: southern target covariance −.179
becomes positive at 24 and returns to −.121 at 72. At 48→72 the better
held Ekman predictions do not offset the turbulent deterioration.

On the [applied grid](../runs/a05/analysis/native.csv), before O02
mapping, area-weighted combined variances in original/P24/P72/F72 order
are 925.02/444.59/558.49/716.79 (W/m²)² but 54.42/20.27/28.24/43.35
(mK/day)², RMS 8.54/5.21/6.15/7.62 × 10⁻⁸ K/s. SD of the signed
area integral is 295/147/188/280 TW north and 424/244/285/405 TW south;
these SDs cannot be added across hemispheres. On O02, multiplying the
mapped tendency back by effective heat capacity gives a flux-equivalent
check, not recovery of native values across partially covered cells.
Annual24 retains 50.81% of that power and 24.07% of its 1°–4° contrast
(33.74 of 140.17 (W/m²)²). Shallow-layer amplification changes both
fractions; the spatial loss clearly predates division by H.

### Spatial structure

[Scale table](../runs/a05/analysis/scales.csv) uses the A03 nested
partitions with physical area weights within each support, both origins.
Contrast is the reduction in area-mean local variance on averaging,
not a wavelength. Regional departure variance = local minus variance of
the area mean; instantaneous spatial variance removes that month's
regional mean, not the cell climatology. They agree for the complete
centered record but need not in a subwindow. Mean-series power is
.4465/.0830/.1410/.4349, versus departure 43.509/18.188/24.694/35.787.
Ratios use a 10⁻¹² squared-unit floor.

|Contrast (mK/day)²|Target|Annual24|P72|F72|
|---|---:|---:|---:|---:|
|1°–2°|2.925|.580|.956|1.365|
|2°–4°|4.235|.996|1.557|2.289|
|4°–8°|5.589|1.747|2.553|3.782|
|1°–4° retained|100%|22.02%|35.10%|51.04%|

[Connected increments](../runs/a05/analysis/spatial.csv), east/north
RMS mK/day per 100 km, are 2.600/2.507, 1.139/1.165, 1.473/1.467,
1.725/1.751. The 1°–4° gain is +13.08 points (+13.02 shifted).
P24→P72 retention: north 25→39%, south 19→30%, Gulf Stream 23→41%,
extension 32→46%, Kuroshio 18→33%, Agulhas 20→31%, interior 21→33%,
Q90 50→60%. Gulf Stream residual power 102.11 against 234.23
contrasts with interior 15.94 against 37.96. Across the 22,052
[footprints](../runs/a05/analysis/maps.npz), unweighted 10th/50th/90th
percentiles of local held skill are 13/42/67% vs 18/46/68%; these
are not independent replicates or the pooled decision metric.

### Time structure

One-sided monthly FFT divided by record length, zero DC, double interior
powers only, boxcar, no trend removal. Parseval checked against population
variance. Annual calendar means were removed, not all near-annual
variability. Finite endpoints, especially incomplete 2026, leak power.
There are only six nonzero bins below 1/7 cycles/year and no evidence
here about decadal predictability or unresolved submonthly forcing.

|Band (cycles/year)|Target (mK/day)²|P24 %|P72 %|F72 %|
|---|---:|---:|---:|---:|
|>1 to 6|34.543|41.88|57.50|82.82|
|1/7 through 1|7.366|43.90|57.35|78.49|
|>0 below 1/7|2.047|27.87|36.53|89.48|

P72 residual fast power 14.084 is not the complement of fitted power.
[Signed covariance](../runs/a05/assessment/covariance.csv), obtained
from the three quadratic moments, is +.779/+.113/−.017 across those
target bands versus +.599/+.092/+.006 at 72. The 1°–4° covariance
difference falls from +.120 to −.004. Lag-one adjacent mean product
after centering divided by full variance is .094 original, .089 at 24,
.076 at 72 but .144/.166 in the two residuals. The residual is neither
spatially uniform nor demonstrably white or independent of ocean state.

[DJF/MAM/JJA/SON](../runs/a05/analysis/seasonal.csv) target power
61.41/42.88/33.16/38.46 falls to 26.12/17.39/13.65/15.97 at 24
and 34.03/24.55/18.88/21.92 at 72. DJF reinforcement (+2.75 covariance)
is understated (+1.75/+1.62); MAM (+.16) overstated (+.78/+.60).
These are calendar seasons, not simultaneous winters.
[Window checks](../runs/a05/analysis/windows.csv) retain the full
climate and center locally within each window. B power in the same
field order is 42.81/18.89/25.22/34.96, L 43.59/18.13/24.33/35.60.
Neither window is an independent replication.

## Does the loss pass through a fixed layer?

For monthly constant heating Q and Δ = 365.25/12 days, solve the
local damped equation exactly at month ends. With a = exp(−86400 Δ γ /
(ρcp H)), the periodic frequency multiplier on Q at bin j is
(1−a)/[γ(1−a exp(−2πij/n))]. Apply at physical cells **before**
volume mapping; use each held block separately. Periodic closure
avoids an arbitrary initial temperature but joins the endpoints.
Increasing H suppresses fast signals more strongly. This is a linear
sensitivity, not an observed temperature or ocean integration.

|H (m)|P24/P72/F72 tendency retained %|P24/P72/F72 temperature retained %|
|---|---:|---:|
|<50|36.2 / 53.1 / 85.1|31.7 / 47.3 / 87.1|
|50 to <150|40.6 / 55.7 / 82.3|39.4 / 48.6 / 82.3|
|≥150|62.0 / 71.1 / 78.8|54.2 / 58.4 / 79.8|
|All|41.6 / 56.5 / 82.4|41.5 / 50.2 / 82.1|

Original local .247295 K² becomes .102570/.124181/.203124.
Residual powers .181131/.133394/.044469 require signed fit–residual
covariances −.018203/−.005140/−.000149. Of .063092 K² original
1°–4° contrast only 13.70/22.12/52.65% survives reconstruction;
fast temperature retention is 41.97/57.12/81.36%. Held thermal skill
improves **13.05→16.96%**. Thus additional variance survives in this
diagnostic, but much less is independently predictable. Differences
between H groups also reflect geography and forcing spectra.

## Interpretation and decision

V03-B improved the earlier pressure representation, but seasonal fits
increased error by 13.64% over Annual24. The present held turbulent
plateau is compatible with estimation error as well as insufficient
predictor information. Increasing dimension alone does not distinguish
those explanations. V03-B2 temperature amplitude gains did not establish
spatial adequacy.

[V04-D](v04d_unreconstructed_atmospheric_forcing.md) supplied the
realized rates, raising B0 local temperature variance by 53.97% in D0
but barely helping deep water and worsening pattern agreement.
[V04-E](v04e_atmospheric_representation.md) compresses joint targets:
its added contrast survives local filtering, but even held projection
requires that month's heating. [V04-F](v04f_f72_historical_forcing.md)
confirms higher B forcing power and higher historical temperature
variance without reliable EOF correspondence or deep recovery.
Historical B0/F0/D0/Argo local temperature variances were
.04292/.06072/.06608/.18119 K². **None is the A05 periodic temperature**.
There is no P72 ocean trajectory. [V04-J](v04j_complete_flux_replay.md)
also added radiation and removed explicit relaxation; realized exchange
embeds SST feedback. [J2](v04j2_damping_sensitivity.md) showed that
weaker relaxation raises amplitude at a persistence and pattern cost.
Neither isolates pressure truncation or justifies retuning.

A03's weak within-region and fast 2°–4° temperature structure and A04b's
limited applied contrast are consistent with a deficient source. A04c's
small short-term refinement response does not eliminate transport,
numerical loss or long-term compensation. O02 sampling and mapping,
reanalysis error, unresolved currents, background gradients and feedback
are structural uncertainties, not covered by deleting validation blocks.
Neither ERA5 nor Argo is error-free. Missing source variance is **not**
an additive or recoverable fraction of the historical model–Argo gap.

**[Outcome B](../runs/a05/assessment/decision.json).** The design uses
V03-B's 7.58% relative error improvement as an order-of-magnitude anchor
(5 points on the present baseline corresponds to 7.54% relative SSE),
A04's 10-point contrast scale and V04-E/F's substantial residuals.
These are practical screens, not significance levels. Gains in contrast
13.08 points (required 10), fast 15.62 and thermal 8.74 (each required
5), thermal held improvement, both hemispheres, five blocks and shifted,
deep and Q90 support pass. **4.8075 < 5** held combined points prevents
A. Rounding or dropping a block could change that judgement. P72 still
lacks 43.50% local power, 64.90% contrast and 49.78% filtered power,
with 61.48% held error (B floors 20/25/10/20%). These last quantities
are target-relative power shortfalls and normalized SSE respectively,
not interchangeable residual variances. The supplementary scale result
reinforces caution without changing the frozen rule.

**One recommendation before V05:** test shrinkage of turbulent regression
slopes within the same P72 pressure span, leaving Ekman unchanged.
Choose the penalty only inside nested training blocks and compare held
1°–4° combined contrast skill with Annual24 and unregularized P72. This
tests whether estimation variance helps explain the contrast loss; a
negative result would not prove pressure contains no further information.
Not authorized or started. No residual reinjection or default change.

## Reproduction and verification

Use the original authenticated inputs and base document bytes in an
isolated reproduction environment with the same absolute path mapping.
Overlay only A05 code, tests and configuration. Seed a fresh runs/a05
with the original declaration, **not** the products; do not refreeze
against today's histories or overwrite evidence. The original freeze
was `experiments/a05.py freeze` before adding the scientific modules.
Use the project virtual environment from the repository root:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
export SSTA_A02C_HISTORY=1 SSTA_A05_HISTORY=1
.venv/bin/python -B experiments/a05.py pressure
.venv/bin/python -B experiments/a05.py north_pair
.venv/bin/python -B experiments/a05.py south_pair
.venv/bin/python -B experiments/analyse_a05.py analysis
.venv/bin/python -B experiments/contrast_a05.py
.venv/bin/python -B experiments/assess_a05.py
.venv/bin/python -B experiments/plot_a05.py figures
.venv/bin/python -B -m pytest -p no:cacheprovider -q tests/test_{atmosphere_skill,original_sources,expanded_annual_forcing,expanded_forcing,f72_historical_forcing,forcing_characterization,forcing_representation,radiative_forcing,surface_feedback,effective_surface_exchange,unreconstructed_forcing,spatial_temporal,regional_refinement,historical_work,connectivity_response,reference_integrity,era5_comparison,prescribed_subsurface}.py
.venv/bin/ruff check --no-cache .
.venv/bin/ruff format --check --no-cache .
```

[172 regression passes](../runs/a05/regression.log), including history,
in 91.88 s. A polar-only benchmark failed the 2e−11 standardization
check (5.61e−9); a representative 24-row strip took 4.45 s to form
the Gram. Both full designs passed unchanged. The first southern
[integral check](../runs/a05/south.log) failed one of 1,148 signed
reductions (maximum absolute difference anywhere 5.75 W). Pairwise
sums on both grids passed at the original 1 W absolute plus 3e−11
relative tolerance; all other northern arrays were bitwise unchanged,
integrals within .25 W. First attempt and source snapshot retained.
No change to the physical operator. Timed pressure, final north/south,
analysis, held supplement and graphics took 254/136/139/302/27/11 s
respectively (about 14.5 min total; first attempts another 196 s).
Peak RSS 2.33 GB, retained about 905 MiB, inside the declaration.

Inspected eight [figure pairs](../runs/a05/figures/) (PDF and PNG):
[chain](../runs/a05/figures/chain.pdf), [spectrum and skill](../runs/a05/figures/skill.pdf),
[variability and residual](../runs/a05/figures/maps.pdf),
[scales and bands](../runs/a05/figures/scales.pdf),
[covariance and blocks](../runs/a05/figures/joint.pdf),
[held skill](../runs/a05/figures/validation.pdf),
[thermal](../runs/a05/figures/thermal.pdf) and
[decision](../runs/a05/figures/decision.pdf). Generated evidence remains
local under runs, not in Git.
