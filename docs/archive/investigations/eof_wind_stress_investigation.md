# Do the saved MSLP EOF regressions explain the partner's mean stresses?

**28 November 2026. Offline investigation only.** This follows the
[circulation reconstruction](circulation_reconstruction.md). No scientific
inputs, partner files, atmospheric forcing, circulation routines, SST model,
API or viewer were modified. No EOF or regression was refitted, no simulation
was run, and no data were downloaded.

“Old” denotes [mean_wind_stress.npz](../../../data/temp/mean_wind_stress.npz); “new”
denotes [mean_wind_stress_new.npz](../../../data/temp/mean_wind_stress_new.npz).

## 1. Finding

**The original 12-mode stress regression products were recovered. None of the
tested, justified reconstructions reproduces either partner archive.**

The distinction between a mean and an anomaly is decisive. Over the documented
January 1979–October 2026 fit sample, the reconstructed stress anomalies average
to less than **9.1×10⁻¹⁷ N m⁻²** at every supported ocean cell. The intercepts
are also essentially zero. Adding the saved calendar-month climatology recovers
the direct ERA5 temporal mean, leaving the previously reported archive
residuals unchanged. The regression intercept is not a missing background stress.

The best simultaneous two-component match among these candidates is the
**SH-predictor, year-round 12-mode reconstruction averaged over the documented
complete-year 1979–2025 evaluation period**, with the original climatology
restored. Its ocean RMS differences are:

| Partner archive | Eastward RMS, N m⁻² | Northward RMS, N m⁻² |
|---|---:|---:|
| Old | 0.00405860 | 0.00268809 |
| New | 0.00304224 | 0.00207947 |

These are only 1.4–2.8% lower than the full-record direct-mean benchmark. Large
local discrepancies remain, both components fail numerical reproduction, and
smaller RMS is not evidence that the partner used this pathway.

For the next fixed-circulation experiment, the defensible background is a
**documented mean of the original absolute ERA5 stress observations**, with an
explicit choice of dates and temporal weights. EOF stress anomalies are suitable
for variability about that background, not a replacement mean. This report does
not prepare or install a new production stress field.

## 2. Recovered products and their meanings

The old workspace remains `/Users/keisha/Desktop/globetest`, inspected at
revision `f3fb7ef74073ab21adeb0b186fdd4b01cc774795`. Relative paths in this section
refer to its `backend/` directory. Product hashes and exact file sizes are in
[the investigation record](../experiment_evidence/runs/eof_wind_stress_investigation/investigation.json).

### Stress coefficient files

Under `diagnostics/mslp_surface_regression/`, all four joint stress files exist:

| File below that directory | Bytes | Predictors / target |
|---|---:|---|
| `northern_hemisphere/joint/eastward_stress.nc` | 156,500,303 | NH MSLP PCs → global eastward stress anomalies |
| `northern_hemisphere/joint/northward_stress.nc` | 157,296,194 | NH PCs → global northward stress anomalies |
| `southern_hemisphere/joint/eastward_stress.nc` | 156,369,357 | SH PCs → global eastward stress anomalies |
| `southern_hemisphere/joint/northward_stress.nc` | 157,104,589 | SH PCs → global northward stress anomalies |

Each file has native ERA5 coordinates: **721 latitudes**, descending
90…−90° in 0.25° steps; **1440 longitudes**, increasing 0…359.75°E. These are
**global targets for each predictor hemisphere**, not disjoint NH/SH target
maps. Both sets cover the same 686,392 ERA5 ocean cells (`lsm<0.5`) and have
missing coefficient/background values over land. There are no missing ocean
fit cells for these targets. Ice-covered ocean locations were retained.

The scientifically relevant arrays are:

| Variable | Dimensions | Units / interpretation |
|---|---|---|
| `coefficient` | mode=12, latitude=721, longitude=1440 | N m⁻² per original EOF-training PC SD; slopes of **monthly stress anomalies** |
| `intercept` | latitude, longitude | N m⁻²; one joint intercept applying to the original standardized PCs |
| `monthly_climatology` | month=12, latitude, longitude | N m⁻²; **absolute** stress calendar-month means over the fit sample |
| `target_mean` | latitude, longitude | N m⁻²; mean of the deseasonalized target, not mean absolute stress |
| `valid_sample_count`, `finite_sample_count` | latitude, longitude | Counts; 574 valid samples at every fitted ocean cell |
| `ocean_mask`, `land_fraction` | latitude, longitude | Dimensionless; primary ocean classification and underlying ERA5 land fraction |
| `r_squared`, `rmse`, variance diagnostics | latitude, longitude | Saved fit diagnostics, not reconstruction coefficients |
| `nested_r_squared`, `nested_rmse` | retained_modes=4, latitude, longitude | Separate diagnostic results for 1/3/6/12-mode fits; do not confuse `retained_modes` with the 12 coefficient modes |

Numerical products are float64. Their attributes state `first_month=1979-01`,
`last_month=2026-10`, `n_samples=574`, `method=joint`, `pilot=0`, original
EOF-training sample-SD units, and regression-sample centring only.

The four corresponding `individual/` stress files were also inspected and
compared. Their `coefficient` **and intercept** have dimensions
`(mode, latitude, longitude)`: each mode was fitted separately. Their sizes are
228,164,648 / 229,343,956 bytes for NH east/north, and
227,744,024 / 228,713,660 bytes for SH east/north. They do not contain twelve
independent climatological backgrounds to be added together.

### PC series and EOF definitions

The fitted PC records are in
`diagnostics/mslp_surface_regression/reports/{north,south}_pc_diagnostics.nc`
(73,136 bytes each). `standardized_pc(time=574,mode=12)` matches the original
EOF file's array **exactly**, with identical calendar months:

`diagnostics/mslp_eof_12/{northern,southern}_hemisphere/1979_2026/eof.nc`.

The original MSLP EOF domains are inclusive **20–90°N** and **90–20°S**,
respectively, both with 281 latitude centres and 1440 longitudes. MSLP monthly
anomalies are weighted by √cos(latitude), without spatial cell standardization
or detrending. The temporal Gram eigensolver supplies standardized
`PC = U sqrt(T−1)`, with unit **sample variance** (`ddof=1`). PCs are dimensionless;
using the unstandardized `pc` array with these stress slopes would mix units.
Original mode ordering and signs are preserved; no PC is rescaled or refitted.

Measured maximum absolute PC time means are **1.886×10⁻¹⁶ NH** and
**2.675×10⁻¹⁶ SH**. Sample SDs lie within 8×10⁻¹⁶ of one. These checks establish
that the reconstruction uses the fitted predictor standardization.

The `monthly_climatology` inside the **EOF file** is MSLP in hPa. It must not
be used as a stress background. Stress climatology is the N m⁻² array in the
**joint stress coefficient file**.

### Documentation and source-code confirmation

The [original atmospheric guide](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/MSLP_SURFACE_REGRESSION.md#L156)
identifies mean-rate stresses and describes common-month anomaly fitting.
[The loader](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/app/mslp_surface_regression.py#L164)
checks the 12 standardized PC series.
[Design.fit](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/app/mslp_surface_regression.py#L300)
centres the predictors and anomaly targets, fits slopes, then saves intercepts
for the original PC coordinates. The
[target preparation](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/app/mslp_surface_regression.py#L463)
subtracts monthly climatologies and saves them in the joint products.
[monthly_anomalies](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/app/mslp_eof.py#L151)
defines the exact subtraction. The metadata confirms that both regression
samples match their EOF training samples.

These are file- and code-verified facts. They do not prove which files the
partner actually received or used.

## 3. What the regression reconstructs

At each ocean location, let τ(t) be the original absolute eastward or northward
stress and Cₘ its mean over all observations in calendar month m. The target is

\[
y(t)=\tau(t)-C_{m(t)},\qquad
\hat y(t)=b+\sum_{k=1}^{12}\beta_k PC_k(t).
\]

To reconstruct absolute stress, restore the **month-specific** background:

\[
\hat\tau(t)=C_{m(t)}+b+\sum_k\beta_k PC_k(t).
\]

The fitted joint intercept is

\[
b=\bar y-\sum_k\beta_k\overline{PC_k}.
\]

Therefore, over the **same fit sample**,

\[
\overline{\hat y}=b+\sum_k\beta_k\overline{PC_k}=\bar y\simeq0.
\]

The monthly anomaly definition makes each month's residual mean zero. Its
sample-count-weighted overall mean is consequently zero, regardless of how
much variance the 12-mode regression explains. This is also the ordinary
least-squares intercept identity. Averaging the fitted anomalies cannot supply
a substantial mean stress over this sample.

For the absolute reconstruction,

\[
\overline{\hat\tau}
=\frac1{574}\sum_{m=1}^{12}n_m C_m+\overline{\hat y}
\simeq\overline\tau.
\]

Here nₘ=48 for January–October and 47 for November–December. Uniformly averaging
12 climatologies instead is an equally weighted annual-cycle background,
**a different statistic**. It was tested explicitly as such.

On a different evaluation subset, PC means need not be zero. The documented
1979–2025 matched evaluation excludes the ten 2026 months but **retains the
574-month climatology and original PC scaling**. Then
`b + beta × subset_PC_mean` may be nonzero. This is a justified subset mean,
not a new fit or a new estimate of the background climatology.

For the individual regressions, summed mode contributions require one overall
intercept `target_mean − sum(beta_individual × PC_mean)`. Adding all twelve
individual intercepts would count the target mean twelve times. The recovered
individual/joint slopes agree to **3.89×10⁻¹⁶ N m⁻² per PC SD** at worst, as
expected from the orthogonal full-sample PCs. The individual intercept identity
holds exactly in the saved arrays. The correct individual reconstruction also
has essentially zero full-sample mean.

NH and SH are alternative global predictor models. Their maps must not be
summed in their overlapping ocean domain. No arbitrary stitching, mixing,
scaling, date search, mode-coefficient averaging or absolute-value operation
was used to force a match.

## 4. Candidates tested and numerical verification

All candidates use exactly modes 1–12, original standardized PCs, and paired
coordinates/common finite masks. The global mean is calculated analytically
from `b + beta × mean(PC)`, avoiding a global monthly reconstruction cube.
A direct month-by-month calculation on a bounded raw-data tile verifies that
this shortcut gives the same answer.

| Candidate | Definition and justification |
|---|---|
| Full anomaly mean, NH and SH | `b + beta × mean(PC)` over 574 months: the direct proposed EOF hypothesis |
| Intercept alone, NH and SH | Diagnostic fingerprint: tests whether an omitted intercept could explain the observed-mean discrepancy; not a valid absolute mean stress |
| Mean PC contribution alone, NH and SH | `beta × mean(PC)`: isolates what averaging the mode contributions adds |
| Full absolute mean, NH and SH | Full anomaly mean + calendar-month background weighted by the actual 574-month sample |
| Full climatology background, NH and SH | Background alone, to isolate the effect of adding regression anomalies |
| Complete-year absolute mean, NH and SH | Fixed year-round coefficients/intercept, 564 original PC months Jan 1979–Dec 2025, original climatology restored; follows the documented annual-sensitivity evaluation convention |
| Balanced climatology, NH and SH | Uniform 12-month climatological annual cycle; a physically interpretable background-weighting check, not a claim about the partner's method |
| Correct individual-mode anomaly mean, NH and SH | Independently saved slopes with one overall intercept; checks the documented individual/joint equivalence |

No preceding seven direct-mean experiments were repeated. The prior
574-month direct mean was read only as a benchmark. Saved climatology weighted
over its sample agrees with that direct mean to RMS **1.025×10⁻¹⁷ eastward**,
**3.937×10⁻¹⁸ northward** N m⁻²; maximum differences
4.441×10⁻¹⁶ / 1.110×10⁻¹⁶ are floating-point summation differences.
NH/SH full absolute means agree to a maximum **2.776×10⁻¹⁷ N m⁻²**.

### Direct checks against the original monthly data

The original `backend/data/3fa99ca792816ec2a9b65bf822235b4a.nc` supplies
`avg_iews` / `avg_inss`, January 1979–October 2026, in **N m⁻²**. They are mean
rates, not accumulated stresses; no time-unit conversion was applied.
The source was neither duplicated nor modified.

A fixed 4×4 ocean tile at **45.25–46°N, 200–200.75°E** was read in twelve-month
chunks for every month, checking each hemisphere's saved fit to both targets:

| Check | Maximum observed error, N m⁻² |
|---|---:|
| Recomputed versus saved monthly climatology, all four fits | **0** |
| Mean residual after applying saved fit | 6.465×10⁻¹⁸ |
| PC–residual covariance, original PC units | 2.958×10⁻¹⁷ |
| Explicit temporal prediction mean versus analytic shortcut | 4.520×10⁻¹⁸ |

The covariance check is the normal-equation test for the existing regression;
no new regression is fitted. It verifies saved-fit arithmetic at this tile,
not predictive skill or a global independent scientific validation. Globally,
the weighted saved background agrees with the earlier full-record raw mean,
and source fingerprints match the recovered input. No global time cube was
loaded into memory.

## 5. Comparisons with the partner archives

Differences below are **candidate minus partner**, in N m⁻². Statistics are
unweighted over common finite spatial cells. Both archive components are finite
on the entire 721×1440 grid. Regression predictions are unavailable on land,
so “global available” and “ERA5 ocean” comparisons both have **686,392** cells.
No land values were filled and no unsupported full-globe reproduction is claimed.
NH/SH below label the **predictor set**, not the target spatial comparison mask.

### RMS differences for physically meaningful absolute candidates

| Candidate | Old τx RMS | Old τy RMS | New τx RMS | New τy RMS |
|---|---:|---:|---:|---:|
| Full-period absolute, NH | 0.00417357 | 0.00273718 | 0.00308534 | 0.00213741 |
| Full-period absolute, SH | 0.00417357 | 0.00273718 | 0.00308534 | 0.00213741 |
| Full-period climatology alone, either | 0.00417357 | 0.00273718 | 0.00308534 | 0.00213741 |
| 1979–2025 absolute, NH predictors | 0.00417942 | 0.00274544 | 0.00311461 | 0.00213834 |
| **1979–2025 absolute, SH predictors** | **0.00405860** | **0.00268809** | **0.00304224** | **0.00207947** |
| Balanced 12-month climatology, either | 0.00416162 | 0.00273075 | 0.00308610 | 0.00212441 |

The best row is the same candidate for both stress components and both archives.
It reduces the old archive's east/north RMS by 2.75% / 1.79%, and the new
archive's by 1.40% / 2.71%, relative to the full-record absolute mean. These
small differences do not identify the partner's source period or processing.

### Bias, maximum difference and correlation

| Candidate / archive / component | Mean difference | RMS difference | Max absolute difference | Spatial correlation |
|---|---:|---:|---:|---:|
| Full absolute / old / τx | +0.00124536 | 0.00417357 | 0.18564152 | 0.99926250 |
| Full absolute / old / τy | −0.00017453 | 0.00273718 | 0.05754814 | 0.99620254 |
| Full absolute / new / τx | +0.00026883 | 0.00308534 | 0.04404740 | 0.99946280 |
| Full absolute / new / τy | −0.00014166 | 0.00213741 | 0.04934127 | 0.99772657 |
| Best SH 1979–2025 / old / τx | +0.00117518 | 0.00405860 | 0.18563995 | 0.99929206 |
| Best SH 1979–2025 / old / τy | −0.00017195 | 0.00268809 | 0.05662378 | 0.99632843 |
| Best SH 1979–2025 / new / τx | +0.00019866 | 0.00304224 | 0.04553430 | 0.99949997 |
| Best SH 1979–2025 / new / τy | −0.00013907 | 0.00207947 | 0.04642593 | 0.99786278 |

All other candidate/region bias, RMS, maximum and correlation values are in
[the comparison record](../experiment_evidence/runs/eof_wind_stress_investigation/investigation.json).
No candidate has exact equality to either archive on the common mask.

### Anomaly-only and intercept hypotheses

The full anomaly mean, intercept alone, mean-PC contribution alone, and correctly
summed individual-mode anomaly mean all have negligible physical amplitude.
Their residuals against the nonzero archives therefore agree to the shown
precision:

| Archive/component | Mean difference | RMS difference | Max absolute difference |
|---|---:|---:|---:|
| Old τx | −0.01840981 | 0.07915937 | 1.32170751 |
| Old τy | +0.00043216 | 0.03001882 | 0.75839792 |
| New τx | −0.01938634 | 0.08346688 | 1.25907810 |
| New τy | +0.00046504 | 0.03114897 | 0.75286420 |

The actual anomaly mean has spatial correlations −0.000251/+0.001036 against
old east/north, and −0.000311/+0.000939 against new east/north. These are
correlations of **roundoff-sized fields**, not physical fingerprints. Correlations
involving isolated intercept/PC-mean roundoff patterns are also recorded but
must not be interpreted as circulation evidence. Their amplitudes are about
14 orders of magnitude below the observed-mean discrepancies.

Maximum absolute joint intercepts are 7.618×10⁻¹⁷ / 1.137×10⁻¹⁶ (NH east/north)
and 6.569×10⁻¹⁷ / 8.984×10⁻¹⁷ (SH east/north). Maximum mean PC contributions
are 3.745×10⁻¹⁷ / 4.504×10⁻¹⁷ (NH) and
5.673×10⁻¹⁷ / 4.440×10⁻¹⁷ (SH). Their sum equals `target_mean` to within
1.233×10⁻³² N m⁻². Neither an omitted intercept nor these mean contributions
can supply the missing stress background or explain the archive residuals.

### Geographic checks and maps

For the full absolute candidate, ocean RMS discrepancies in the northern
extratropics (centres ≥20°N) are old 0.00368644/0.00315532 and new
0.00269823/0.00237062 (east/north). Southern extratropical values (≤20°S) are
old 0.00525489/0.00280664 and new 0.00364228/0.00220072. Thus the residual is
not confined to an arbitrary NH/SH overlap band.

[Old-archive maps](../experiment_evidence/runs/eof_wind_stress_investigation/differences_old.png) and
[new-archive maps](../experiment_evidence/runs/eof_wind_stress_investigation/differences__new.png)
show east/north residuals for the full absolute reconstruction, the best SH
1979–2025 reconstruction, and the full anomaly-only mean. Absolute residual
panels share ±0.015 N m⁻² colour limits; the anomaly-only residual uses ±0.2.
Grey is unavailable land, and colour saturation does not clip numerical values.
The best-candidate maps retain the broad residual patterns seen in the
full-record background comparison. Neither changing predictor hemisphere nor
retaining the complete-year mean contribution removes those patterns.

## 6. Numerical fingerprints and limits of the conclusion

The testable full-period fingerprint is extremely restrictive:

- The reconstructed mean anomaly is effectively zero, whereas partner minus
  observed background has RMS 0.0021–0.0042 N m⁻².
- Adding climatology returns the observed background; it does not generate a
  new mean-stress map distinct from the source mean.
- Both predictor hemispheres yield the same full-sample background mean to
  roundoff. No documented global stitching or sum is required or justified.
- Saved regression products are ocean-masked, while partner stress archives
  include finite land values. A direct export from the regressions alone cannot
  explain the complete partner arrays without additional unprovided processing.

The justified complete-year case provides a nonzero, but insufficient, mean
contribution. SH subset PC means reach **0.02023 original PC SD**, rather than
roundoff. Its anomaly mean has ocean RMS **0.00028304 eastward** and
**0.00015440 northward** N m⁻² (local absolute maxima 0.00477012/0.00380110).
Including the changed climatology-month weights makes the total correction
relative to the full mean RMS 0.00031484/0.00017591.

Spatial correlations of this total correction with **partner minus full
background** are old 0.3561/0.3084 and new 0.1725/0.3659 (east/north). The
correction does not match the discrepancy in amplitude or spatial pattern, and
the explicit residuals in section 5 remain. These checks are recorded in
[matched-year fingerprints](../experiment_evidence/runs/eof_wind_stress_investigation/matched_year_fingerprints.json).
No scaling or offset was fitted to turn a correlation into a match.

**Ruled out by these calculations:** the recovered full-period anomaly mean,
its intercept, its mean PC contribution, correctly reconstructed full-period
absolute stress, the documented complete-year evaluation, and uniform annual
climatology weighting as exact explanations of either archive.

**Not established:** that the partner never used any EOF file. Different inputs,
unrecorded subsets, another regression revision, or incorrect processing could
produce different answers; no such procedure was invented or searched here.
The supplied archives contain no dates or processing metadata with which to
select such a hypothesis. Approximate agreement is not provenance.

## 7. Recommendation and remaining questions

For a geographically fixed mean circulation, use the **original absolute ERA5
stress averaged over a deliberately documented interval**, with units N m⁻²
and east/north direction conventions retained. The fully recovered available
record is January 1979–October 2026. If equal representation of seasons is the
priority, a separately specified complete-year interval such as 1979–2025 is
more straightforward than an incomplete final year. The scientific experiment
should decide the interval; this investigation does not choose it by whichever
archive happens to match best.

Keep the background climatology separate from EOF stress variability. Recovering
absolute monthly variability requires `stress_climatology[month] + intercept +
beta @ standardized_PC`, with the intercept once and the original predictor
standardization. A fixed mean should come directly from observations rather
than discarding the regression residuals over an arbitrary subset.

Before using either partner archive as an observational mean, request:

1. The exact regression files/revision, PC files, coefficient type (joint or
   individual), variables and mode-axis operations they used.
2. The averaging dates and temporal weights for each old/new archive.
3. Whether the input was absolute ERA5 stress, deseasonalized anomalies,
   regression predictions, or a calendar-month climatology.
4. The source of any restored climatological stress and any land filling,
   hemispheric combination, standardization or unit conversion.
5. The generating script or notebook and the reason for the old/new difference.

The appropriate conclusion is that **the recovered, correctly interpreted EOF
products do not explain either mean-stress archive through the tested pathways**.
The partner's upstream stress provenance remains unresolved.

## 8. Reproducibility, checks and scope

The independent [analysis module](../../../src/ssta_model/analysis/eof_wind_stress.py)
contains mean-prediction/climatology arithmetic, common-mask statistics and the
read-only investigation. It imports no circulation or model-integration code.
The [thin runner](../../../experiments/investigate_eof_wind_stress.py) takes the old
workspace explicitly. It hashes original regression/PC/source files and both
partner archives before and after inspection, checking they remain unchanged.
The previous direct-mean cache is optional and fingerprinted when available.

```sh
.venv/bin/python experiments/investigate_eof_wind_stress.py \
  --old-repository /Users/keisha/Desktop/globetest
.venv/bin/pytest -q
.venv/bin/ruff check .
```

The existing visualization extra supplies matplotlib; no dependencies were
added. Generated means, comparison JSON, maps and logs stay ignored under
[runs/eof_wind_stress_investigation/](../experiment_evidence/runs/eof_wind_stress_investigation).
`candidate_means.npz` contains numerical mean fields in N m⁻², not a monthly
simulation or new production forcing file. No raw global monthly data copy is
written. The original 3.8-GB file remains in its original location.

[Six focused tests](../../../tests/test_eof_wind_stress.py) check the explicit versus
analytic prediction mean, correct intercept cancellation with nonzero PC means,
sample-count-weighted climatology, NaN preservation, invalid dimensions/months,
and common-mask statistics with undefined constant-field correlation.
A zero PC mean is explicitly tested with missing coefficients so numerical
matrix optimizations cannot silently convert missing support to zero.

Final validation: **98 Python tests passed**, including the six new tests and
all existing solver tests; **Ruff passed**. All inspected original inputs and
all 15 partner-file hashes are unchanged. Only this report and standalone
offline analysis/test code are committed; no generated scientific files,
figures, scientific parameter changes or production integration are included.
