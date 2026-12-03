# V03-A — Atmospheric forcing characterization

The current reconstruction retains **30.34% of turbulent heat-flux variance** on
V02-R's physical active area during February1979–January1984. Its fixed-H
pointwise temperature-tendency retention is **22.22%**. It is substantially
more spatially coherent and EOF-concentrated than the original ERA5 target.
However, turbulent forcing is **not preferentially more persistent locally**:
its mean monthly lag1 correlation is0.070 versus0.077 for the target.
The forcing hypothesis is supported for missing amplitude and spatial complexity,
not established as the explanation of O02's excessive temperature persistence.

Recommend one subsequent controlled comparison: **replace only turbulent
heating with the existing seasonal12-PC reconstruction**, with its original
coefficients/PCs, unchanged Ekman heating and all existing physical/numerical
settings. It raises tendency retention to31.92% without tuning to Argo.
This is a proposal; no V03-B, dynamical integration or forcing change ran.

## Actual V02-R source chain

The [definition](../configs/v03a_atmospheric_forcing_characterization.toml) reuses
the [accepted baseline](v02r_fixed_layer_baseline.md), [O02](o02_statistical_evaluation.md),
[notation](notation.md), [forcing provenance](model_data_and_process_provenance.md),
and [M01 preservation/retention guidance](m01_storage_cleanup_completion.md).
The sibling remains read-only; no new regression fitting or atmospheric
preprocessing pipeline was introduced.

| Runtime element | Actual implementation and verified convention |
|---|---|
| Predictors | 12 MSLP PCs per hemisphere; original1979–October2026 EOF-training sample SD normalization, ddof1; no restandardization, detrending or sign changes |
| Heat target | ERA5 `avg_slhtf + avg_ishf`, monthly mean-rate latent+sensible turbulent exchange, W/m², downward-positive; subtract the saved574-month calendar climatology |
| Regression | Joint year-round slopes; the NH and SH bases are used on their respective model hemispheres, not added as two global reconstructions |
| Applied heat | `sum(beta_k * PC_k)`, held fixed within each completed integration month; deliberately omit the source intercept and monthly climatology |
| Stress | Same original PCs and annual joint eastward/northward stress slopes; target `avg_iews`/`avg_inss` minus their saved574-month climatologies, N/m²; slope-only anomalies |
| Ekman heating | `Mx'=tau_y'/(rho*f)`, `My'=-tau_x'/(rho*f)`; `Q_Ek'=-rho*cp*(Mx'*gx+My'*gy)`; the original10–85° transport cutoff and strict wet gradient support remain |
| Gradient | Fixed annual mean of twelve1979–2025 ERA5 SST climatologies; a provisional surface proxy for fixed-layer mean temperature, not an observed layer-average gradient |
| Coarsening | Exact existing native0.25°→model0.5° physical active-area means; Ekman native supported heat divided by full active footprint area, without inflating partial support |
| H and units | Authoritative fixed V02-R H; rho1025 kg/m³, cp3990 J/(kg K); prescribed pointwise tendency is `86400*Q/(rho*cp*H)` K/day |
| Surface feedback | Raw turbulent proxy has no SST-feedback adjustment; separate uniform damping `-gamma*Theta'`, gamma16.072239642825945 W/(m² K) |
| Radiation | Absent from runtime; available radiation/net-flux products were not silently substituted |
| Circulation | CNES/E3 mean circulation unchanged; variable Ekman anomaly advection remains OFF |

The imported heat slopes match the sibling joint turbulent slopes **bitwise**.
PC histories match the saved upstream predictor diagnostics **bitwise** over
all574 months. Full-record sample variances differ from1 by at most a few e−15.
Independent native-cell checks reproduce saved sample target, reconstructed and
residual variances at30 spatial tiles. Those original diagnostics use ddof1;
new comparisons use population normalization consistently.

Reconstructed native→coarse heat coefficients match runtime cache slopes within
1.07e−14 W/m² per PC; Ekman bases match within1.43e−14. Annual source intercepts
are at most1.27e−13 W/m² on native model-active cells, so their omission is
measured negligible here, not assumed universally. Seasonal12-PC intercepts,
retained in alternative predictions, are at most1.11e−13/7.34e−14 W/m² north/south.

Twelve full-field applied-source comparisons cover turbulent and Ekman heating
in both hemispheres for February1979, February1980 and January1984. They match
saved **actual month-integrated increments divided by calendar duration** within
**9.72e−17 K/day**. No integration was repeated for these checks.

An initial comparison omitted the existing shared polar thermal degree of
freedom:720 northern cap cells differed, although they cover only6.845e−6 of
northern active area. The correct applied cap tendency is the **volume-weighted
mean** of pointwise Q/(rho*cp*H), preserving integrated heat. It resolves the
comparison at roundoff; inactive Antarctic cap cells remain inactive. The initial
failure and a partial pass stopped to test that edge case remain separate.
No geometry, boundary or physical/numerical policy was changed.

Pointwise tendency maps/statistics below implement the requested Q/H scaling
before that special cap reduction; the actual applied cap is separately verified.
O01 common footprints used for complexity diagnostics exclude exact poles.

## Samples, support and estimators

Primary sample: **February1979–January1984**,60 monthly prescribed forcing
values. These are monthly source fields, not the model's saved endpoint
anomalies. January1979 initialization is excluded. Context: **January1979–
October2026**,574 months, the existing regression-training record. The latter
is an in-sample context and cannot substitute for five-year performance.

Primary geography is unchanged V02-R active support:129,365 coarse cells,
**228.207065 million km²**. Coarsening uses original native active-area weights;
statistical reductions use actual coarse physical area. H bins are<50,50–150,
≥150 m. Mean-current context uses existing native total transport/H and volume
aggregation, retaining unknown vector support as unknown. Strong-current means
speed≥0.2 m/s; rapid applied obduction means rate>1/(30 days). These are diagnostic
bins, not changed model parameters or causal classifications.

At every cell and for each selected sample, subtract the local temporal mean
for covariance/variance. No detrending, spatial recentering or cellwise
standardization occurs. Residual is **target minus reconstruction**. New variance
uses1/N. Retained variance means Var(reconstruction)/Var(target); it is not
necessarily prediction R², particularly after subsetting and nonzero mean error.

The actual identity is checked locally:

`Var(target) = Var(reconstruction) + Var(residual) + 2 Cov(reconstruction,residual)`.

Maximum normalized closure error across saved heat/Ekman/combined maps is
**2.94e−15**. Covariance is computed after every subset/remapping operation.
Full-record projection covariance is near roundoff here; it was not set to zero.

## Missing variance and fixed-H relevance

Area-weighted means of local population variances on full model support:

| Sample / source | Original flux variance W²/m⁴ | PC flux variance W²/m⁴ | Flux retained | Original tendency variance K²/day² | Tendency retained |
|---|---:|---:|---:|---:|---:|
| V02-R months — turbulent | 613.052 | 185.998 | **30.34%** | 4.07285e−5 | **22.22%** |
| V02-R months — Ekman | 190.192 | 109.368 | **57.50%** | 1.00169e−5 | **44.71%** |
| V02-R months — combined | 913.517 | 365.816 | **40.04%** | 5.27125e−5 | **28.89%** |
| Full training — turbulent | 648.001 | 182.620 | 28.18% | 4.36498e−5 | 20.37% |
| Full training — Ekman | 187.205 | 101.605 | 54.27% | 9.80006e−6 | 41.96% |
| Full training — combined | 925.023 | 348.832 | 37.71% | 5.44175e−5 | 26.46% |

During the V02-R months, turbulent residual variance is421.838 W²/m⁴ and
3.16080e−5 K²/day². Its signed reconstruction/residual covariance is
+2.60807 W²/m⁴; **twice** that is5.21614, not zero. Ekman residual variance is
85.8737 W²/m⁴, with twice-covariance−5.04969. Combined residual variance is
533.284, with twice-covariance+14.4169. Full-training turbulent residual is
465.381 W²/m⁴; its reconstruction/residual covariance is−2.50e−14 W²/m⁴.
Area-mean local temporal correlations are0.518/0.693/0.554 for turbulent/
Ekman/combined in the V02-R sample; these are not regional-mean correlations.

Turbulent spatial differences:

| Domain/bin | Flux retained | Tendency retained | Residual tendency variance K²/day² |
|---|---:|---:|---:|
| North | 31.88% | 22.36% | 5.13656e−5 |
| South | 28.91% | 21.97% | 1.90508e−5 |
| North Atlantic | 39.32% | 27.82% | 3.68449e−5 |
| North Pacific | 27.64% | 24.60% | 4.53374e−5 |
| South Atlantic | 29.52% | 26.55% | 1.44867e−5 |
| Southern Indian | 30.06% | 21.61% | 2.71654e−5 |
| H<50 m | 19.48% | 17.53% | 1.26484e−4 |
| 50≤H<150 m | 25.12% | 23.26% | 2.92026e−5 |
| H≥150 m | 46.34% | 43.35% | 3.85545e−6 |
| Speed≥0.2 m/s | 33.07% | 25.24% | 4.34132e−5 |
| Rapid applied obduction | 31.50% | 23.45% | 6.52731e−5 |

Shallow areas have greatest missing tendency variance per unit area. H<50 m
contributes34.66% of total area-weighted turbulent residual tendency variance,
50–150 m62.44%, and H≥150 m2.90%. Strong-current and rapid-obduction bins are
locally elevated, but contribute only5.34%/2.00% of the total; these overlapping
bins must not be added. North Pacific contributes26.01%, North Atlantic13.10%,
South Atlantic5.64%, Southern Indian15.17%; other model areas remain included.

Current DJF/MAM/JJA/SON flux retention is33.07/30.89/29.21/26.82%; tendency
retention25.51/24.62/22.45/15.25%. Seasonal changes therefore matter, especially
in H-weighted heating.

The geographical correlation between turbulent tendency retention and O02's
model/Argo temperature-variance ratio is only**0.114/0.049** for Argo A/B on
common footprints. Deep-H forcing retention is comparatively high, whereas O02
found a large deep-H temperature deficit. The forcing loss is substantial but
its spatial ratio is not a complete explanation of O02. Historical periods,
geometry/operator choices and dynamical filtering differ; forcing and temperature
variance ratios must not be equated.

## Spatial complexity and temporal structure

Apply the unchanged O01 physical-volume operator to coarse **prescribed K/day
tendencies**, on22,052 O01-T common footprints with their original active-overlap
areas. This compares physically weighted layer-tendency directions; it is not a
direct area-average flux in W/m². Original O02 basin masks and four saved,
stratified within-basin pair lists are reused exactly, with their area-product
weights, great-circle distances and land/common-support screen.

Covariance EOFs use domain-normalized area fractions and temporal Gram matrices,
never a dense spatial covariance. Spectra retain absolute eigenvalues in
K²/day², numerical rank and cumulative-accounting information. No per-cell
standardization or model/observational PC time correlation occurs.

| Turbulent tendencies, V02-R months | First-five EOF fraction | EOF1 eigenvalue K²/day² | Mean local lag1 r | Regional-mean lag1 r |
|---|---:|---:|---:|---:|
| Original target | **31.52%** | 2.90541e−6 | 0.077 | 0.319 |
| Current PC reconstruction | **58.83%** | 1.52381e−6 | 0.070 | 0.147 |
| Residual | **29.26%** | 1.83030e−6 | 0.092 | 0.282 |

Original/residual60-month rank is59; current combined-hemisphere forcing rank
is24, consistent with12 predictors per hemisphere. Full-context turbulent
first-five fractions are22.30/52.59/19.65%, with original/residual rank562 after
full-record calendar anomaly removal. Absolute reconstructed mode energy is
smaller despite its larger fractional concentration. Maximum EOF reconstruction
error is2.39e−14 and variance-accounting error1.36e−20 K²/day².

At400–800 km, turbulent tendency spatial correlations are:

| Basin | Original | Current PC | Residual |
|---|---:|---:|---:|
| North Atlantic | 0.656 | **0.792** | 0.564 |
| North Pacific | 0.689 | **0.840** | 0.618 |
| South Atlantic | 0.667 | **0.841** | 0.559 |
| Southern Indian | 0.658 | **0.854** | 0.567 |

Thus the reconstruction preferentially retains broad spatial structures and
misses more localized variance. This can contribute to O02's spatial smoothing
and EOF concentration; it does not isolate ocean diffusion, advection or forcing
causality. Pair sampling is descriptive, not an independent-grid-cell confidence
interval or exhaustive spatial covariance.

Missing turbulent variance is locally weakly correlated from month to month,
but **not systematically faster than the retained field**. Its lag3/6 r is
0.029/−0.012, versus0.017/−0.060 for PC heating. Regional residuals can be
persistent: full-context combined-domain regional lag1 is0.636 versus0.150 for
PC heating and0.656 for the target. These are spatial averages without detrending,
not proof of a particular decadal process or a stationary noise model.

Ekman tendencies differ: mean local lag1 is0.085 target,0.121 PC,0.033 residual;
here the reconstruction does retain more persistent monthly components.
Combined heating has0.079 target,0.079 PC and0.084 residual. There is no
universal “PC reconstruction creates excessive persistence” result. O02's
long-lived temperature anomalies require ocean-response/process investigation.

The ACF estimator is pairwise Pearson with separate lag-segment means and
finite-pair counts; constant series are undefined. Primary lags1–12 have59–48
pairs. Local maps retain lags1/3/6, and regional curves remain distinct from
area-mean local persistence. No AR(1) or extrapolated e-folding inference is made.

## Existing nested annual and seasonal alternatives

“Annual” below means **year-round coefficients applied monthly**, not a new
annual-mean regression. Seasonal predictions use each actual saved nested
1/3/6/12-PC coefficient/intercept set. Lower seasonal fits are **not** truncated
from incompatible12-PC coefficients. Targets, clocks, masks and estimators are
identical within each new comparison.

| PCs | V02-R months annual / seasonal tendency retention | Training annual / seasonal tendency retention |
|---|---:|---:|
| 1 | 1.70% / 2.49% | 1.93% / 2.93% |
| 3 | 6.81% / 10.23% | 6.03% / 8.93% |
| 6 | 12.01% / 17.82% | 11.20% / 16.17% |
| 12 | **22.22% / 31.92%** | **20.37% / 28.57%** |

Seasonal12-PC heat-flux retention is38.80% versus30.34% in the V02-R sample,
and35.29% versus28.18% in training. Primary residual tendency variance falls
from3.16080e−5 to2.85448e−5 K²/day². The improvement is meaningful but leaves
most variability unresolved. Its primary reconstruction/residual covariance is
negative (−4.08e−7 K²/day²); subset retained variance must not be called explained
variance without accounting for covariance and mean error.

Existing native global-ocean coefficient diagnostics show year-round versus
seasonal pattern correlations ranging0.174–0.949 for the saved selected
predictors. They retain original spatial amplitude and sign conventions; this
is a seasonal pattern change, not only uniform amplitude multiplication.
Existing regional series also show no uniform persistence improvement: during
V02-R months, NH-PC global-ocean reconstructed regional lag1 changes0.203→0.077,
SH-PC0.186→0.154. In training, changes are0.150→0.186 and0.237→0.235.
These saved series use native global-ocean support: each hemisphere labels an
alternative predictor basis, not a disjoint ocean. They are context rather than
substitutes for model-support/local diagnostics.

Seasonal fits use only143/144 samples per season rather than574 per annual fit
and have more parameters. All comparisons are **in-sample**. More retained
variance does not establish independent predictive skill or better ocean/Argo
agreement. Full dated/masked source comparisons are retained, not refitted.

## Wind stress and cross-mechanism covariance

On model support, eastward/northward stress reconstruction retains63.55%/51.52%
of original stress variance in V02-R months,61.82%/50.47% in training. Missing
stress variance remains substantial. Applying identical transport, gradients,
support and H gives the Ekman losses reported above:42.50% of flux variance,
55.29% of tendency variance omitted in the primary sample. Unsupported native
Ekman heating is omitted exactly as in the solver, without renormalizing partial
coastal footprints; omission is not measured physical zero.

Turbulent and Ekman sources have positive covariance. For the primary sample,
area-mean variance of their flux sum is:

`913.517 = 613.052 + 190.192 + 110.273 W²/m⁴` for the original targets,

`365.816 = 185.998 + 109.368 + 70.451 W²/m⁴` for current PC reconstructions.

The final term is **twice** cross-mechanism covariance, not another forcing
variance. For tendencies those terms are1.96707e−6 and1.70322e−6 K²/day².
Training terms are9.67626e−7 and1.39637e−6. Shared PCs retain cross-source
relationships; simply adding variances would understate combined variability.
No variable Ekman advection was enabled, and fixed-gradient heating is not a
complete time-varying transport sensitivity.

## Radiation, feedback and physical interpretation

The raw turbulent ERA5 target is a **net exchange proxy**, not established
atmosphere-only forcing F′. With `Q'=F'-gamma*Theta'`, regressing Q′ on pressure
PCs does not explicitly remove SST-driven feedback correlated with those PCs.
Adding explicit model damping can overlap with feedback already present in the
proxy. Neither the size nor independence of that overlap is established here.
No gamma refit or forcing-amplitude calibration to Argo was performed.

The existing radiation investigation is at
`globetest/backend/diagnostics/mslp_radiation/`; feedback is at
`globetest/backend/diagnostics/sst_feedback/`. M01's source-fingerprint distinction
is retained: original execution versions of the regression module are recoverable
at`7117d2098859b96201a088cb4e54f0ed941d71a9`, seasonal module/diagnostics at
`77d5394494d85d1bbf63104dd8a4052b57c68927`. Current generator bytes were not
silently substituted for execution evidence, and no workflow was regenerated.

Radiation uses compatible downward-positive W/m² monthly anomalies, original
PC scaling and year-round/four-season coefficients. It contains SW, LW, their
sum and net turbulent+radiative alternatives. On the saved native global-ocean
mask with NH PCs, year-round full-record retention is12.71% turbulent,
5.51% SW,10.10% LW,6.01% radiation and12.39% net. Original radiation variance
is93.214 W²/m⁴ and net757.904, versus turbulent551.730. Component covariance
matters; these variances cannot be added independently. These **global source-mask**
figures are not V02-R-support percentages: the latter are recalculated above.
The absent radiative component cannot be evaluated as a simple amplitude boost.

Feedback products estimate local time-independent feedback from SST-leading
lag covariance, retain uncertainty/reliability flags and form adjusted targets
approximately`Q'+gamma_est*SST'`. They use SST, not fixed-layer Θ′, with fixed
open-water/reliability support, sea-ice restrictions and saved ENSO/lag
sensitivities. Their source mask is309.102 million km² for the cited NH-PC
context, versus362.850 million km² in the radiation context. These masks are
not interchangeable with the original model support.

Within that feedback mask, saved raw→adjusted turbulent retention changes
12.51%→15.60%, and raw→adjusted net12.27%→14.77%. Adjustment does not recover
most variance or prove independent atmosphere-only forcing. Applying it to this
fixed-H model would require explicit assumptions about SST versus Θ′ feedback,
mask gaps, the estimation lag and compatibility with existing uniform damping.
The entire residual must **not** be prescribed as independent atmospheric noise:
it includes unresolved atmospheric variability, ocean-driven exchange, imperfect
regressions/reanalysis and cross-mechanism relationships.

## Ranked next experiments — recommendations only

1. **One seasonal12-PC turbulent-only sensitivity**, with a freshly matched
   same-policy control if subsequently authorized. Retain current Ekman source,
   PCs, H, circulation, gamma, kappa, boundaries, initialization and half-day
   CN/ABA policy. This isolates the existing seasonal reconstruction's extra
   spatial directions/variance while holding the current raw-flux feedback
   convention fixed. Evaluate temperature amplitude, EOF concentration and
   coherence; do not expect it alone to cure local persistence or the entire
   variance deficit. Do not fit amplitudes to Argo.
2. **Compatible radiation-component sensitivity**, after explicitly matching
   climatology, masks, heat sign, PC scaling and component covariance. Keep the
   turbulent/Ekman definition fixed to isolate that missing process.
3. **Feedback-adjusted forcing formulation**, only after resolving the SST–Θ′
   mismatch, support and damping-overlap assumptions. This is physically
   informative but changes more assumptions than the first comparison.
4. **Residual/stochastic or full-flux sensitivity**, only with a justified joint
   spatial/temporal/cross-component representation and explicit feedback treatment.
   The residual is not ready-made independent noise; no such model was fitted.

Missing forcing plausibly contributes to amplitude and spatial-complexity losses.
Weak geographic associations and the persistence counterexample prevent assigning
all O02 discrepancies to it. Controlled ocean-response experiments remain needed.

## Products, cost and verification

[Compact successful products](../runs/scientific_analysis/v03a_atmospheric_forcing_characterization/verified_analysis/)
contain hemispheric flux/covariance maps, common-footprint tendency/ACF maps,
regional/seasonal and nested-fit statistics, compact spectra, reused-pair
coherence, runtime reconstruction checks, source fingerprints and integrity.
[Initial and partial evidence](../runs/scientific_analysis/v03a_atmospheric_forcing_characterization/)
remains separate, including the unprojected polar comparison and partial northern
maps. Existing files were not deleted, moved, corrected or overwritten.

Exactly four PNG/PDF figure families were produced:
[1: flux variance](../runs/scientific_analysis/v03a_atmospheric_forcing_characterization/verified_analysis/figure_1.png),
[2: missing tendency/H relevance](../runs/scientific_analysis/v03a_atmospheric_forcing_characterization/verified_analysis/figure_2.png),
[3: complexity/persistence/coherence](../runs/scientific_analysis/v03a_atmospheric_forcing_characterization/verified_analysis/figure_3.png),
[4: alternatives/covariance/radiation](../runs/scientific_analysis/v03a_atmospheric_forcing_characterization/verified_analysis/figure_4.png).
Shared colour limits retain amplitude differences; saturation does not censor
scientific values.

Preflight available space was approximately38.6 GB; the output estimate was
<150 MB. The successful processing pass took **182.335 s**, including its initial
preservation check. Supplemental saved-CSV review took approximately4.75 s wall
time. Two earlier failed/partial characterization attempts add uninstrumented
cost: their post-preflight logged intervals alone were67.15 and69.12 s. These
are lower-bound intervals, not an invented aggregate runtime. Original logs and
source archives are retained. No model integration time is included because
none ran. Peak successful-process RSS was **2.562 GB**, above the approximate
1.5 GB planning estimate but bounded independently of full native space-time size.

Successful outputs before final sealing occupied about39 MB; retaining all
attempt evidence and supplemental diagnostics totals about56 MB, with exact
final bytes recorded in finalization. No full monthly reconstruction cube,
raw NetCDF copy, dense spatial covariance, new immutable geometry or Cesium
product was written. The sibling's data and existing user ignore modification
remain unchanged. Historical and final source fingerprints are separate;
post-analysis saved-CSV review/finalization changes are declared explicitly.

**455 Python tests pass**, including seven focused aggregation/covariance/
seasonal-fit/tendency/polar checks, with Ruff lint and formatting checks. Existing
read-only preservation and final input/output integrity checks cover O02 and
its preceding scientific chain; original execution evidence is never rewritten.
Poor model agreement is a finding, not an acceptance failure.

```sh
# Existing products: read-only verification only
.venv/bin/python experiments/characterize_v03a_forcing.py verify
```

The process command refuses existing output destinations. No V03-B starts
implicitly, and no physical or numerical defaults have changed.
