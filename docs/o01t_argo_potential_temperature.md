# O01-T — Argo potential-temperature conversion

O01-T provides a **qualified potential-temperature candidate for O02**, referenced
to zero sea pressure, using the unchanged O01 native-H physical-volume operator.
Conversion and numerical verification succeeded without losing any O01 common
support. The original O01 source-temperature products and withheld acceptance
remain unchanged. No model integration, O02 comparison, EOF, parameter change,
new observational acquisition, salinity research pipeline or Cesium change ran.

## Sources and qualification

The supplied `data/raw/RG_ArgoClim_Salinity_2019.nc` is2,216,207,772 bytes,
SHA256 `6189df73dfe6a39b6bd523ba361ebde2fd97f718381204738dc6009f44f3eaf4`.
It matches temperature **exactly** in raw TIME, LATITUDE, LONGITUDE and PRESSURE,
including their coordinate conventions. Both have180 consecutive historical
months January2004–December2018,145×360 horizontal centres and58 pressure levels
2.5–1975 dbar. No interpolation or monthly extensions were used.

Salinity variables are `ARGO_SALINITY_MEAN(PRESSURE,LATITUDE,LONGITUDE)` and
`ARGO_SALINITY_ANOMALY(TIME,PRESSURE,LATITUDE,LONGITUDE)`. Their actual units are
**Practical Salinity Scale78**, establishing Practical rather than Absolute
Salinity. Both are float32, with missing/fill sentinel−999 and no scale/offset
packing. Global attributes are empty; mask fields and coordinate attributes match
the historical temperature format. Full actual metadata, dimensions, coordinate
values, reference long names, sizes and fingerprints are in
`source_verification.json` under the independent scientific output directory.
The partner script and both raw NetCDFs were preserved byte-for-byte.

The supported reconstruction is historical `mean + anomaly` for both ITS-90
temperature and Practical Salinity. Evidence includes the
[RG provider](https://sio-argo.ucsd.edu/RG_Climatology.html),
[Zanowski et al.2019, section2](https://doi.org/10.1029/2019JC015032), and
[Sharp et al.2023](https://essd.copernicus.org/articles/15/4481/2023/essd-15-4481-2023.html).
The [NASA/JPL HOMaGE historical processing example](https://github.com/podaac/HOMaGE/blob/main/mod_dl_cv_SIO.jl)
adds the static means to historical anomalies before thermodynamic conversion.
That is corroboration, **not provider certification of these exact supplied
files**. Its Conservative Temperature target, zero-filling and integration
choices were not copied. Historical reconstruction is distinguished from the
provider's annual-cycle convention for post2018 monthly extensions.

Temperature metadata still lacks an explicit potential/in-situ standard name or
reference-pressure certification. Primary evidence supports an in-situ
interpretation and does not establish that these files already contain potential
temperature. The new product is therefore explicitly **conditional on the
historical in-situ/PSS78 interpretation**. A documented alternative interpretation
must not be silently subjected to another conversion. Plausible ranges alone do
not prove a convention, and the measured correction does not remove this caveat.

## Conversion, observation operator and fixed support

[The guarded conversion](../src/ssta_model/data/argo_thermodynamics.py) uses the
existing GSW3.6.19 dependency, in float64:

```python
SA = gsw.SA_from_SP(SP, pressure, longitude, latitude)
theta = gsw.pt0_from_t(SA, temperature, pressure)
```

Temperature and SP are reconstructed **absolute profiles before conversion**.
`theta` is potential temperature at0 dbar, not Conservative Temperature.
Missing sentinels are decoded first. Nonfinite inputs, negative SP, negative
pressure, invalid latitude, nonfinite/negative SA and nonfinite conversion results
are rejected explicitly. In particular negative SP is never passed to GSW's
zero-coercing behavior. There were **zero invalid required inputs, negative SP,
missing required salinity samples or conversion failures** in retained O01 cells.

O01's immutable overlap geometry, local native H, areas, volumes and computational
mapping were read directly. The existing pressure-to-depth conversion and
piecewise-linear trapezoids, interpolation at each H and constant shallow surface
extension were reused. No H remapping or alternative operator was selected.
Only required level/footprint pairs were converted:342,519 per month, drawn from
49 of58 source levels. Monthly slices bound memory; no four-dimensional source
cube was duplicated.

Each footprint retains its original complete physical layer and weights for all
180 months. Joint support requires valid required reference fields, salinity
availability, reconstructed inputs and conversion results throughout the record.
There is no partial-layer renormalisation or salinity substitution.

| Support | Cells | Physical area, million km² |
|---|---:|---:|
| Original O01 and retained joint, total | 22,052 | 191.618811 |
| North | 7,273 | 65.027914 |
| South | 14,779 | 126.590897 |
| Retained E3 portion | — | 185.271044 |
| Retained active fringe | — | 6.347767 |

**All coverage-loss categories are zero**: missing absolute references, salinity
availability, invalid thermodynamic inputs, GSW failure and integrated-state
validity. Active temperature support remains distinct from E3 transport support.
Mapped profiles are assumed horizontally representative inside each O01 footprint;
subgrid horizontal temperature structure is not inferred.

## Measured thermodynamic effect

All comparisons use the identical joint support, original operator and
calendar-month estimators. Primary reference2004–2018 has15 samples per calendar
month; sensitivity2008–2018 has11. No detrending, spatial recentering,
standardisation, clipping or smoothing was applied.

| Potential minus reconstructed source temperature | Absolute temperature | Deseasonalised anomaly |
|---|---:|---:|
| Area-time RMS K | 0.00943029 | **0.000251578** |
| Signed weighted mean K | −0.00828089 | 8.61e−18 |
| Mean absolute difference K | 0.00828089 | 0.000150958 |
| Weighted p95 absolute difference K | 0.0168445 | 0.000505918 |
| Weighted p99 absolute difference K | 0.0236789 | 0.00100707 |
| Maximum local absolute difference K | 0.0435805 | **0.00648606** |

The largest absolute correction is−0.0435805 K in October2011 at57.5°N,54.5°W,
effective H1170.03 m. The largest anomaly correction is+0.00648606 K in
August2013 at42.5°N,43.5°W, effective H232.586 m, interval midpoint
16August2013 12:00. Its actual native H spans201.085…246.468 m, and required
SP spans34.7250…35.2840. Actual profiles, pressure, SA, potential temperature,
H limits and independent native integrals are retained in
`real_profile_verification.json`. No large local correction was clipped.

| Scope | Anomaly correction RMS K | Relative change in area-mean local temporal variance |
|---|---:|---:|
| North | 0.000258397 | −0.08104% |
| South | 0.000248002 | −0.10572% |
| Effective H<50 m | 0.0000759995 | −0.03048% |
| 50≤H<150 m | 0.000178808 | −0.07237% |
| H≥150 m | 0.000394708 | −0.16923% |

These H ranges are descriptive reporting bins, not scientific selection or
fitted physical parameters. Absolute correction generally increases with depth;
anomaly sensitivity also reflects variable source profiles, especially fronts.

Area-weighted **local temporal variance** changes from0.206155234 to0.205961819 K²:
−0.000193415 K², **−0.0938200%**. This is not pooled space-time variance.
Maximum absolute local variance change is−0.00391757 K² at41.5°S,52.5°W;
relative cellwise changes range−0.82539…−0.00992%. Regional area-mean series
have the following temporal standard deviations:

| Region | Source std K | Potential candidate std K |
|---|---:|---:|
| North Atlantic | 0.098142 | 0.098099 |
| North Pacific | 0.157752 | 0.157707 |
| South Atlantic | 0.102330 | 0.102283 |
| Southern Indian Ocean | 0.119361 | 0.119299 |

Regional correction norms and representative anomaly percentiles are saved in
`comparison_metrics.json`. Global area-time anomaly p01/median/p99 change from
−1.203957/−0.008161/+1.279943 K to−1.203341/−0.008160/+1.279412 K.

The anomaly correction equals the actual integrated absolute correction minus
its own calendar-month climatology to **2.037e−14 K**. It is small but not zero;
the entire pressure correction does not cancel. Primary/sensitivity calendar
residuals are below1.26e−14/1.10e−14 K. The reconstructed source comparator
matches original O01 anomalies within1.78e−14 K. Annual source-layer means and
the supplied static reference differ by at most0.0001149 K; they were not forced
to exact equality. Seasonal/reference checks for both T and SP are retained at
four real profiles.

## Source quality and remaining qualification

Required reconstructed temperature ranges−2.8310…31.7590°C, SP28.4060…39.7210,
and SA28.5402…39.9086 g/kg. These ranges support diagnostics, not certification.
The coldest required mapped sample is **−2.83099997°C**, June2007 at79.5°N,
3.5°W and2.5 dbar, SP32.3890. Its GSW air-free freezing temperature is
−1.77243563°C: the supplied mapped estimate is **1.05856 K below freezing**.
This source-quality flag is preserved explicitly in
`supplementary_source_and_variance_checks.json`.

It is a finite supplied value, not a decoded sentinel or negative-salinity
coercion. The approximately1e−5 K conversion there does not explain or repair the
cold value. No unrequested freezing-based censoring or change to O01 support was
introduced. Numerical conversion validity must not be confused with independent
physical validation of each mapped estimate. Early sparse mapping, missing
uncertainty/profile counts, polar/coastal representativeness and the original
O01 limitations remain. O02 should retain this flag and the source interpretation.

## Products, verification and reproducibility

Independent data are under
[`data/processed/argo_fixed_layer/potential_temperature/`](../data/processed/argo_fixed_layer/potential_temperature/):
`argo_fixed_layer_potential_temperature.nc` and the2008–2018 sensitivity file.
Candidate names and metadata explicitly preserve the convention qualification:
`theta_candidate`, `theta_prime_candidate`, `theta_climatology_candidate`.
Absolute fields use ITS-90°C at0 dbar; anomalies and corrections use K.
The dataset also retains the joint source anomaly, absolute/anomaly corrections,
counts, mask, dates/bounds and compact H/area/volume metadata. Immutable O01
native geometry and model-volume weights are referenced, not rebuilt.

[Independent diagnostics](../runs/scientific_analysis/o01t_argo_potential_temperature/)
contain exactly three PNG/PDF figure families: real profiles and absolute/anomaly
conversion; spatial correction/variance/H dependence; joint coverage and regional
anomalies. Original O01 figures and decisions remain untouched. Successful
processing took63.569 s after preparation/preservation setup; supplementary
read-only audits reused the products. No conversion or model run was repeated.

Focused verification reuses17 O01 tests and adds5 thermodynamic tests: exact
alignment, invalid/missing salinity, zero-pressure identity, published pt0 values,
GSW release-distributed salinity check casts, conversion order and anomaly
identity, and fixed joint support. Four real profile cases match direct GSW and
independent explicit native-H integrals; the worst quadrature discrepancy is
7.11e−15 K across those cases. **436 full Python tests pass**, with
Ruff lint/format checks. The existing third-party Starlette/httpx warning remains.

Two bookkeeping issues are explicit: the initial count writer warned when
casting unavailable cells, but saved counts were checked as exactly0 outside
support,15 inside and11 for sensitivity. The future writer initializes zero
count fill directly; no data rewrite was needed. The full-suite layout test
initially rejected a Finder `.DS_Store` file. It now excludes only that exact
Git-ignored metadata filename, while retaining all scientific layout checks.
The metadata file was left untouched; the original test bytes and before/after
hashes are retained as a declared test-source change. All other inventoried
original files, including O01, V02-R and raw inputs, are checked byte-for-byte.
Execution-time source archives and final verification-source fingerprints remain
separate; original execution fingerprints are never rewritten.

With existing verified O01 products and supplied raw files, the reproducible
command for a new output area is:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  .venv/bin/python experiments/prepare_o01t_argo_potential_temperature.py process
```

Existing products are protected from overwrite. Read-only verification is:

```sh
.venv/bin/python experiments/prepare_o01t_argo_potential_temperature.py verify
```

## Decision for O02

Recommend **the converted0-dbar potential-temperature candidate**, primary
2004–2018 climatology, on the unchanged full-record joint native-H volume
support, with the original source-temperature product retained as sensitivity.
The correction preserves all O01 coverage and changes variance by less than0.1%
in the area-weighted aggregate. It improves thermodynamic alignment with the
theoretical target under the documented interpretation; it does not establish
better agreement with V02-R.

Acceptance and recommendation are **explicitly qualified by the historical
in-situ/PSS78 mean-plus-anomaly interpretation**, not unconditional provider
certification. The measured anomaly sensitivity is small, including a6.486 mK
local maximum, so residual convention ambiguity is quantitatively bounded by
this tested conversion sensitivity, not dismissed or treated as proof of the
source definition. That measured difference is not a universal error bound.
The flagged sub-freezing source estimate also prevents treating numerical
verification as blanket physical validation. O02 and V03 were not started.
