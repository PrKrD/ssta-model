# Verification of the partner's ERA5 mean stresses and Ekman pumping

**28 November 2026 — read-only scientific verification.** This resolves the
source-mean questions left open in the [partner audit](partner_circulation_audit.md),
[circulation reconstruction](circulation_reconstruction.md) and
[EOF investigation](eof_wind_stress_investigation.md). Those reports record what
could be established before these source files were supplied.

## 1. Executive summary

**Both partner mean-stress archives are reproduced exactly**, including every
value, coordinate and finite-value mask, by averaging the corresponding supplied
monthly stresses in float64 with equal weight per month:

- [Old archive](../../../data/temp/mean_wind_stress.npz): `iews` and `inss` from
  [era5_wind_stress.nc](../../../data/temp/era5_wind_stress.nc).
- [New archive](../../../data/temp/mean_wind_stress_new.npz): `avg_iews` and `avg_inss`
  from [era5_mean_wind_stress.nc](../../../data/temp/era5_mean_wind_stress.nc).

Both sources cover **January 2005–December 2020, 192 months**. They use different
ERA5 stress parameter families, not different dates: monthly averages of
instantaneous **analysis** stress versus monthly **forecast mean-rate** stress.
Both already have N m⁻² units. Neither requires division by 86,400 or an
accumulation interval. No wind-velocity-to-stress conversion is involved.

The difference between independently reconstructed source means equals the
old/new NPZ difference **exactly** in both components. The processing difference
needed to explain the archives is **zero**. Their original scripts were not
found, so their implementation details cannot be claimed from inspection.

The unchanged spherical Ekman kernel recovers the new pumping archive exactly
and the old ocean pumping to roundoff (maximum 6.776×10⁻²¹ m s⁻¹); annualized
arrays and both validity masks agree exactly. The wind-source change explains
the pumping change without a different numerical operator.

**Recommendation:** of the two supplied parameter products, prefer the
**forecast mean-rate stresses** used by the new archive. This is supported by
parameter semantics and ECMWF's documented low-ocean-stress issue for analysed
instantaneous stress, not by the filenames. However, its 2005–2020 averaging
period is a separate choice: it does not represent the whole 1979–2026 model
record. A future fixed-circulation experiment should explicitly select its
period and weighting using this mean-rate parameter family. Nothing is
installed in the production model by this verification.

## 2. Actual source locations, sizes and hashes

The files were supplied in **docs/** in this checkout, rather than the stated
`data/temp/` location. They were read in place, neither moved nor copied, and
are **not included in the commit**. Explicit source-path arguments keep the
verification independent of that incidental location.

| Source | Bytes | SHA-256 |
|---|---:|---|
| [era5_wind_stress.nc](../../../data/temp/era5_wind_stress.nc) | 570,338,406 | `c435af5eceed33729d461a9eaee704a7f780d09fc9027b5a4a72339cd46ca25b` |
| [era5_mean_wind_stress.nc](../../../data/temp/era5_mean_wind_stress.nc) | 571,743,076 | `aae7f5d986f9305bd072a82ef98208c7c32871e7578ddf107c039c9bdbc32471` |

[verification.json](../experiment_evidence/runs/era5_mean_stress_verification/verification.json)
records complete inspected attributes, raw-field counts, comparisons, and
before/after hashes for the supplied sources, every partner input, current
ERA5 mask, existing circulation kernel and verification implementation. The
optional earlier-source comparison also records that original source's hash.

Both files are CF-1.7 NetCDF with ECMWF institutional metadata, GRIB centre
`ecmf`, subcentre 0. Their recorded GRIB-to-NetCDF conversion dates are
**25 October 2026 15:50** (old) and **26 October 2026 22:51** (new), using
cfgrib 0.9.15.1 / ecCodes 2.48.2. These are conversion timestamps, not the
observation period. `expver` is `0001` throughout both files; `number` is a
scalar realization coordinate. Original retrieval requests and GRIB files were
not supplied, so a fuller retrieval history is still unavailable.

## 3. NetCDF contents and interpretation

### Shared geometry, time coverage and missing values

Both datasets have dimensions `(valid_time=192, latitude=721, longitude=1440)`.
Each component has **199,342,080** stored monthly values, decoded as float32.
Spatial coordinates are float64:

- Latitude descends 90°N to 90°S, spacing −0.25°.
- Longitude increases 0 to 359.75°E, spacing +0.25°, without a duplicated 360°.
- All 192 year/month labels are unique and contiguous, with 16 occurrences
  of each calendar month. Both files have exactly the same year/month sequence.
- The old labels are at 00:00 on the first of the month; the new labels are
  at 06:00. These are monthly-product labeling conventions, not evidence of
  two different 192-month periods. Comparisons align by calendar year/month,
  not by requiring those hour stamps to match.
- Encoding declares `_FillValue=NaN`; GRIB metadata also records the generic
  missing sentinel 3.4028234663852886×10³⁸. Decoded full-field inspection found
  **zero NaNs and zero infinities in all four variables**.
- There is no source land–sea mask variable. Stress values are supplied over
  land as well as ocean. Ocean classification is applied separately for
  diagnostics and pumping; source land values are not ocean circulation.
- NetCDF storage chunks are `(48,181,360)`. The verification reads spatial
  tiles holding all 192 months, about 50 MB of float32 data per full component
  tile, rather than the entire global monthly cube.

### Variables and GRIB identities

| File | Variable | Long name | GRIB ID | GRIB type | Step type | Units |
|---|---|---|---:|---|---|---|
| Old | `iews` | Instantaneous eastward turbulent surface stress | 229 | `an` | `avgua` | N m⁻² |
| Old | `inss` | Instantaneous northward turbulent surface stress | 230 | `an` | `avgua` | N m⁻² |
| New | `avg_iews` | Time-mean eastward turbulent surface stress | 235041 | `fc` | `avgad` | N m⁻² |
| New | `avg_inss` | Time-mean northward turbulent surface stress | 235042 | `fc` | `avgad` | N m⁻² |

Both conversion histories explicitly select **stream `moda`**, monthly means
of daily means. The old variables retain their instantaneous-parameter names,
but their **stored samples are monthly averages**, not 192 individual hourly
instantaneous observations. The new variables average the forecast mean-rate
parameters. These are distinct source quantities, not alternative names or
unit encodings of one identical stress array.

The GRIB grid is regular latitude/longitude with earth-relative vectors
(`GRIB_uvRelativeToGrid=0`), surface level and step units recorded as hours.
There is no explicit step dimension or complete forecast-step-range record in
these files. The monthly mean-rate units and parameter identities establish
that no extra accumulation conversion is needed; the labeling hour alone is
not an accumulation duration.

For contrast, accumulated stresses `ewss`/`nsss` have IDs 180/181 and units
N m⁻² s. Neither supplied file contains them. ECMWF distinguishes mean-rate
parameters from accumulated quantities and documents the `moda` monthly
aggregation in its [ERA5 documentation](https://confluence.ecmwf.int/plugins/viewsource/viewpagesrc.action?pageId=76414402).

Monthly raw-field extrema across **all land and ocean**:

| Variable | Minimum, N m⁻² | Maximum, N m⁻² | Finite fraction |
|---|---:|---:|---:|
| `iews` | −5.358021 | +5.187805 | 100% |
| `inss` | −3.202118 | +3.611148 | 100% |
| `avg_iews` | −5.529245 | +5.168836 | 100% |
| `avg_inss` | −3.205535 | +3.658454 | 100% |

These global extrema must not be interpreted as typical open-ocean stresses;
no physical plausibility claim is based on land-contaminated global extrema.
The saved comparisons provide separate statistics for ERA5 ocean cells.

## 4. Partner scripts: what is and is not available

Neither **calculate_ekman.py** nor **calculate_mean_stress_new.py** was found
in the current repository, the supplied folder, or the old workspace's backend.
Searches included ignored data paths. The supplied folder still contains only
the previously audited [ekman_pumping_new.py](../../../data/temp/ekman_pumping_new.py)
and [combine_subduction.py](../../../data/temp/combine_subduction.py) as Python scripts.
Neither named mean-building script was executed or imported.

Consequently, a line-by-line comparison of those two scripts is **not possible**.
The partner's statement that they are almost identical remains a statement
about unavailable code, not a verified source-code result. In particular,
missing-data handling, variable-casting order and exact averaging API cannot
be identified uniquely from sources with no missing monthly values.

The numerical results below establish a sufficient reconstruction independently:
select the documented component variables, preserve their signs, average all
192 months equally with float64 accumulation, and save `tau_x`, `tau_y`,
`latitude`, `longitude`. A method can be recovered numerically without claiming
to know the absent script's syntax or every branch of its behavior.

## 5. Independent mean-stress reconstruction

For each component and location, the matching calculation is

\[
\bar\tau_x=\frac1{192}\sum_{m=1}^{192}\tau_{x,m},\qquad
\bar\tau_y=\frac1{192}\sum_{m=1}^{192}\tau_{y,m}.
\]

All source values enter unchanged in N m⁻², with positive eastward/northward
component directions as labeled. No sign reversal, density factor, drag law,
climatological-anomaly subtraction, EOF projection, seconds conversion or
fitted scaling is used. These are absolute stresses, not stress anomalies or
stress calculated from mean winds; neither source contains wind-velocity inputs.

[temporal_mean](../../../src/ssta_model/analysis/mean_stress_verification.py#L14)
implements this calculation independently. It preserves missing support rather
than replacing missing months with zero. Since these actual files have no
missing samples, skip-NaN and strict finite means would be observationally
indistinguishable here; the partner's unprovided missing-data policy remains
unverified.

### Exact coordinate, mask and numerical agreement

Every archived coordinate equals its source coordinate exactly. Reconstructed
and archived fields have shape **721×1440**, dtype **float64**, and finite values
at all **1,038,240** locations. There are **zero gained or lost valid cells**.
The preferred existing ERA5 `lsm<0.5` classification contains **686,392** nodes.

| Archive/component | Global / ocean common cells | Mean bias | RMS difference | Max absolute difference | Correlation |
|---|---|---:|---:|---:|---:|
| Old τx | 1,038,240 / 686,392 | **0** | **0** | **0** | 1 |
| Old τy | 1,038,240 / 686,392 | **0** | **0** | **0** | 1 |
| New τx | 1,038,240 / 686,392 | **0** | **0** | **0** | 1 to floating roundoff |
| New τy | 1,038,240 / 686,392 | **0** | **0** | **0** | 1 to floating roundoff |

Differences are reconstruction minus archive, N m⁻². Global and ocean results
are independently zero. This is **exact array-value reproduction**, not a
correlation-based inference or merely a tolerance match. Pearson correlation
can round to 0.9999999999999999 even for exactly equal operands; direct equality
and zero residuals are the decisive checks.

### Precision and temporal weighting alternatives

Float32 accumulation of the original monthly arrays is a scientifically
motivated precision check. It does not give exact agreement with the float64
archives, but its errors are very small:

| Archive/component | Global float32 RMS error | Global float32 max error |
|---|---:|---:|
| Old τx | 1.876×10⁻⁸ | 5.712×10⁻⁷ |
| Old τy | 1.227×10⁻⁸ | 5.017×10⁻⁷ |
| New τx | 1.801×10⁻⁸ | 7.898×10⁻⁷ |
| New τy | 1.138×10⁻⁸ | 3.576×10⁻⁷ |

All values are N m⁻². Such precision effects cannot explain old/new differences
of order 10⁻³–10⁻² N m⁻². Float64 reproduction needs no relaxed tolerance.

For a continuous-time rather than equal-month mean, a justified alternative is

\[
\bar\tau_{\rm days}=\frac{\sum_m d_m\tau_m}{\sum_m d_m},
\]

where the 192 month lengths total **5844 days**, including leap days. It fails
to reproduce the archives:

| Archive/component | Global RMS difference | Ocean RMS difference | Global max difference |
|---|---:|---:|---:|
| Old τx | 0.00021406 | 0.00015249 | 0.00532143 |
| Old τy | 0.00017388 | 0.00010895 | 0.00562988 |
| New τx | 0.00022125 | 0.00016202 | 0.00546746 |
| New τy | 0.00017855 | 0.00011472 | 0.00568305 |

Thus the recovered archive statistic is equal-month averaging, not day-weighted
averaging. Each month occurring 16 times also makes it equivalent, up to
summation roundoff, to equally averaging twelve calendar-month climatologies.
This equivalence does not identify which syntactic route the partner used.

Averaging monthly means to form a multi-year mean is a valid aggregation. It
is **not an erroneous double division or double normalization**. Applying a
second division by time to an already N m⁻² field would instead give incorrect
units and magnitudes; none is needed or supported by these results.

## 6. Explanation of the old/new difference

The two mean fields have identical periods, coordinates, source precision,
complete temporal support and matching equal-month arithmetic. Their ERA5
parameters and analysis/forecast processing differ. The computed identity

\[
(\bar\tau_{\rm new,source}-\bar\tau_{\rm old,source})
-(\bar\tau_{\rm new,archive}-\bar\tau_{\rm old,archive})=0
\]

holds **exactly everywhere** for both components. Thus the archive difference
is fully accounted for by the two supplied source arrays. There is no residual
requiring a different mean-building script, scale factor or mask.

New minus old source means:

| Component / region | Mean difference | RMS difference | Max absolute difference | Spatial correlation of the two means |
|---|---:|---:|---:|---:|
| τx, global | +0.00067396 | 0.00612343 | 0.34402081 | 0.99835691 |
| τy, global | +0.00009561 | 0.00448598 | 0.57151590 | 0.99721368 |
| τx, ERA5 ocean | +0.00097653 | 0.00461008 | 0.19027071 | 0.99978421 |
| τy, ERA5 ocean | −0.00003288 | 0.00187528 | 0.04935823 | 0.99880240 |

Units are N m⁻²; statistics are finite-cell, unweighted spatial comparisons.
The [source-difference figure](../experiment_evidence/runs/era5_mean_stress_verification/source_differences.png)
shows ocean stress differences and the corresponding pumping difference under
each coastal-mask policy. Colour limits saturate for readability; numerical
arrays are not clipped.

This also explains why earlier reconstructions failed: their source was
**1979–October 2026 mean-rate stress**, whereas the matching new mean is
**2005–2020**, and the old mean additionally uses the instantaneous-analysis
parameter family. The earlier seven trial periods did not include 2005–2020.
EOF maps are unnecessary to recover either archive.

A bounded independent consistency check compared the new file with the earlier
long-record mean-rate source, selecting exactly 2005–2020 at a 4×4 ocean tile
(45.25–46°N, 200–200.75°E). All **3072 monthly samples per component match
exactly**, including timestamps. This confirms the expected same-product link
at the tested tile; it is not claimed as a global bytewise identity of the two
NetCDF products. No new global long-record mean experiment was run.

## 7. Ekman pumping: complete source-to-output verification

The existing [Ekman kernel](../../../src/ssta_model/analysis/circulation.py#L93) was
imported **without modification**. Its density, spherical geometry, cyclic
longitude derivative, variable Coriolis parameter, cutoff and signs remain:

\[
f=2\Omega\sin\phi,\quad
M_x=\frac{\bar\tau_y}{\rho_0 f},\quad
M_y=-\frac{\bar\tau_x}{\rho_0 f},\qquad
w_{Ek}=\frac{\partial_\lambda M_x+\partial_\phi(M_y\cos\phi)}{R\cos\phi}.
\]

R=6,371,000 m, Ω=7.2921×10⁻⁵ s⁻¹, ρ₀=1025 kg m⁻³. Transport is m² s⁻¹;
pumping is m s⁻¹ and positive upward. Thus future positive-downward subduction
would use a minus sign for this term; no subduction is calculated or integrated
in this task. Differentiating τ/f retains Coriolis latitude dependence.

For direct archive comparison, both reconstructed stresses use the **same
partner mask**: `lsm<0.05` at the centre and four derivative neighbours, with
cyclic east/west neighbours. The original f cutoff of 10≤|latitude|≤85° is
unchanged; differentiating its NaN boundary reduces supported latitude rows.

| Product from reconstructed source stress | Finite cells | Changed validity cells | Mean difference, m s⁻¹ | RMS difference | Max absolute difference | Correlation |
|---|---:|---:|---:|---:|---:|---:|
| Old versus ekman_pumping_ocean.npz | 528,377 | 0 | 7.627×10⁻²⁶ | 5.738×10⁻²³ | 6.776×10⁻²¹ | 1 |
| New versus ekman_pumping_new.npz | 528,377 | 0 | **0** | **0** | **0** | 1 |

The old maximum error is only 2.14×10⁻¹³ m yr⁻¹, consistent with final-bit
floating arithmetic. It is reported as a roundoff match, not exact equality of
the m s⁻¹ array. The new rate array is exact. Multiplication by **31,557,600 s
per year** gives **exactly matching annual arrays for both products**. No
original script has been inferred from this rounding behavior.

The new-minus-old pumping difference under the shared strict mask has RMS
**1.80652×10⁻⁷ m s⁻¹ = 5.70095 m yr⁻¹**, mean −0.20480 m yr⁻¹, maximum
absolute difference about **346.73 m yr⁻¹**, and spatial correlation of the two
pumping fields 0.996104. This change is driven by the source stress difference;
the operator and mask are identical.

### Preferred ERA5 ocean classification, evaluated separately

Using the existing **lsm<0.5 classification**, while still requiring a fully
oceanic derivative stencil, gives **550,892** finite pumping cells for each
source. This adds **22,515** cells relative to the strict mask and loses none.
On common support, changing the mask changes **no pumping value at all**.
It changes availability, not the differentiated stress or the formula.
The production mask itself is never changed or eroded on disk.

On the broader stencil, new-minus-old pumping RMS is about **10.402 m yr⁻¹**;
it includes additional coastal locations with strong gradients. This larger
RMS does not establish that either mask is more physically accurate. Missing
stencils, equatorial singularity exclusion, and the retained high-latitude
cutoff remain limitations. Neither mask supplies a complete existing SST
active-domain circulation field. No missing pumping is set to zero and no
archive is overwritten.

## 8. Scientific assessment and recommendation

There is a substantive reason to prefer the new **mean-rate parameter family**.
ECMWF documents that analysed instantaneous ocean surface stresses can be too
low because of surface-roughness initialization. The problem also affects
instantaneous forecast step zero; forecast accumulations avoid that initial
step issue. Mean-rate products average the same forecast processing intervals
rather than using the analysed instantaneous stress. This supports the
mean-rate choice here; it does not prove every local old/new difference is
caused solely by that issue. See the current
[ECMWF known-issues documentation](https://confluence.ecmwf.int/plugins/viewsource/viewpagesrc.action?pageId=76414402).

Accordingly:

1. **Among these two supplied sources, use `avg_iews` / `avg_inss` rather than
   analysed `iews` / `inss` for a fixed background Ekman diagnostic.** Their
   existing N m⁻² units are appropriate; no further time conversion is needed.
   Over ocean they represent atmospheric turbulent surface stress, rather than
   a velocity-derived approximation. Sea-ice/coastal interpretation still needs
   the experiment's stated surface-exchange assumptions.
2. **Treat temporal representativeness as a separate decision.** The verified
   new archive is an equal-month **16-year 2005–2020** mean, not a 1979–2026
   mean. A matched full-observational-record background can use the already
   available longer-record mean-rate source, with a deliberately chosen
   complete-year or full-record interval. This verification does not create
   such a new mean or install one in the model.
3. **Specify weights explicitly.** Equal-month averaging exactly recovers the
   partner climatology. Day-weighted averaging better represents elapsed-time
   momentum input when that is the intended statistic, but would deliberately
   be a different field. Neither should be substituted silently.
4. **Keep mask and derivative support explicit.** Finite land stresses do not
   imply ocean coverage. Nearshore mixed ERA5 cells, derivative sensitivity,
   sea ice and unsupported high latitudes remain separate physical uncertainties.
   The existing spherical kernel is numerically reproducible, not a guarantee
   of locally accurate coastal pumping.

Thus the new source is preferable **because of parameter provenance**, not
because its filename says “new” or because it yields stronger pumping. The
original monthly rates are absolute stresses; no climatological background,
regression intercept or anomaly reconstruction needs to be added.

## 9. Remaining uncertainties and reproducibility

Still needed from the partner: the two generating scripts and original CDS/MARS
requests or GRIB provenance. Their absence limits verification of literal
implementation, unobserved missing-data branches, forecast-step selection and
retrieval settings. It does **not** prevent exact recovery of the supplied mean
fields or near-exact recovery of their pumping chain.

The [verification module](../../../src/ssta_model/analysis/mean_stress_verification.py)
and [thin command](../../../experiments/verify_mean_stress.py) are standalone analysis
code. They use the existing circulation kernel without editing it, validate
metadata/coordinates, test float64/float32/day-weighted means, and fingerprint
all original inputs before and after reading. Generated products stay under
[runs/era5_mean_stress_verification/](../experiment_evidence/runs/era5_mean_stress_verification).

```sh
.venv/bin/python experiments/verify_mean_stress.py \
  --old-source docs/era5_wind_stress.nc \
  --new-source docs/era5_mean_wind_stress.nc
.venv/bin/pytest -q
.venv/bin/ruff check .
```

Primary diagnostics are `verification.json`, `old_reconstruction.npz`,
`new_reconstruction.npz` and `source_differences.png`. NPZ stress fields are in
N m⁻², pumping fields in m s⁻¹; `w_strict` and `w_reference` distinguish coastal
mask policies. The source-difference summary is also saved locally. All outputs
are Git-ignored, and no original NetCDF is duplicated.

[Five focused tests](../../../tests/test_mean_stress_verification.py) cover equal/month-
duration weighting, preservation of rate units, float32/float64 output behavior,
non-finite monthly support, invalid weights/dimensions and separate global/ocean
comparison masks. Final validation: **103 Python tests passed**, including all
existing scientific solver tests; **Ruff passed**. Source, partner, processed-mask
and circulation-kernel hashes remain unchanged. The commit contains only this
report and independently tested offline verification code. The two supplied
NetCDF files remain untracked in their original location.
