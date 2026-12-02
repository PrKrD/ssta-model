# O01 — Argo fixed-layer observational preparation

O01 constructs and verifies a **reference-relative source-temperature anomaly
product**, using the exact V02-R fixed-layer geometry. Its numerical integration,
calendar subtraction and integrity checks pass. **It is not certified as
potential-temperature Θ′.** The source file does not state that thermodynamic
convention, and primary literature explicitly converts RG in-situ temperature
to potential temperature. This limitation prevents unconditional acceptance as
the theoretical potential-temperature comparator. It is recorded in the data
attributes and acceptance decision, not hidden behind the symbol Θ′.

No model integration, model–Argo skill statistic, variance ratio, EOF, fitting,
forcing change, V03 experiment, additional observational download, salinity
processing, video generation or Cesium change was performed.

## Supplied inputs and actual source contents

Both original files remain unchanged:

| Input under `data/raw/` | Bytes | SHA-256 |
|---|---:|---|
| `Week4_video_deseasonalised.py` | 12,764 | `bd5cefb9a8b764e45cd095a4b892bf707129ec0be57669aac756b2b0cd6cb7c6` |
| `RG_ArgoClim_Temperature_2019.nc` | 2,216,207,772 | `89e75f8e891cfca338e55b39633a6213071ff6be910caba62983e31e4af34481` |

The supplied NetCDF is **NETCDF3_CLASSIC**, with no global attributes or internal
version identifier. Its filename, variable long names and coverage identify it
with the RG2019 historical release; that identification agrees with the
[provider's product documentation](https://sio-argo.ucsd.edu/RG_Climatology.html).
Full raw attributes, all coordinate values, dimensions, paths, sizes and hashes
are retained in `source_verification.json` and `additional_source_metadata.json`.

Actual coordinates are:

- TIME: 180 half-integer monthly labels,0.5…179.5, `months since 2004-01-01`;
  **January2004–December2018**, consecutive, unique and complete.
- LATITUDE:145 increasing centres,−64.5…79.5°N, spacing1°.
- LONGITUDE:360 increasing centres,20.5…379.5°E; periodic, spacing1°.
  Output is sorted to−179.5…179.5°, without a duplicate seam.
- PRESSURE:58 strictly increasing levels,2.5…1975 dbar, positive down.

`ARGO_TEMPERATURE_MEAN(PRESSURE,LATITUDE,LONGITUDE)` is static and
`ARGO_TEMPERATURE_ANOMALY(TIME,PRESSURE,LATITUDE,LONGITUDE)` is monthly.
Both are float32 with units literally `degree celcius (ITS-90)`, fill/missing
sentinel−999, and no scale/offset packing. No annual-cycle, reference-calendar
or mapping-error variable is present. `BATHYMETRY_MASK` contains finite0/1
values and−9 missing; `MAPPING_MASK` contains finite675,975,1025,1175,2000
values and−9 missing, with a long name describing mapping pressure limits.
The latter is **not a Boolean mask or an uncertainty estimate**. Neither mask
is assigned an invented interpretation: integration validity follows the actual
finite required temperature samples. No local extension file was found or merged.

The non-CF month coordinate is decoded from its actual origin and offsets,
not an assumed180-date list. Outputs use real-calendar monthly bounds and
explicit interval-midpoint labels; these are monthly mapped analyses, not
instantaneous measurements. Time and bounds share consistent CF elapsed-hour
encoding. Original numeric month labels and source units are retained separately.
Named xarray dimensions are validated and transposed explicitly; reversed
monotonic latitude/pressure are supported, but duplicate/non-monotonic axes,
duplicate seam points and unverified units are rejected.

## Temperature reference convention and precise remaining blocker

The historical anomaly field demonstrably retains seasonal variability. At
45.5°N,29.5°W, its surface calendar-month means range approximately−2.38…+3.60 K.
The provider's statement that **monthly extensions** are relative to an annual
cycle is not imposed on this historical field.

The original files do not supply a `standard_name`, potential-temperature
reference pressure or an explicit in-situ/potential/Conservative Temperature
distinction. Evidence consulted includes:

- [RG provider documentation](https://sio-argo.ucsd.edu/RG_Climatology.html):
  historical release, non-CF status, mapping and early-network limitations.
- [Zanowski et al.2019, section2](https://doi.org/10.1029/2019JC015032): explicitly
  converts RG in-situ temperatures to potential temperature.
- [Sharp et al.2023, section2.2 and appendixA](https://essd.copernicus.org/articles/15/4481/2023/essd-15-4481-2023.html):
  identifies the RG2019 analysis and treats its temperature as in-situ before
  thermodynamic conversion.
- [MPAS-Analysis documentation](https://mpas-dev.github.io/MPAS-Analysis/1.13.0/users_guide/obs/roemmich_gilson_argo.html)
  calls an earlier release potential temperature. That different description is
  disclosed, not used to certify the supplied file.

The defensible interpretation is source temperature with an in-situ
interpretation supported by primary literature; **potential-temperature identity
is unverified**. No assumed salinity or unnecessary conversion was introduced.
Temperature processing is independent of salinity availability. Provider-level
clarification of the supplied variable's thermodynamic definition is the precise
remaining convention issue. An in-situ-to-potential conversion, if actually
needed, is not an additive fixed-reference correction and cannot be certified
from temperature alone under the present constraints.

Accordingly the primary fields are named `source_temperature_reference_relative`,
`source_temperature_prime` and
`source_temperature_climatology_reference_relative`, not absolute/potential θ.
No absolute fixed-layer temperature or absolute climatology is published.
`MEAN+ANOMALY` is not silently declared a verified absolute reconstruction.

For a fixed linear operator L and unchanged support, calendar subtraction gives
`L(M+A)-clim_month(L(M+A)) = L(A)-clim_month(L(A))` for a time-independent M.
The identity is demonstrated on the actual source mean/reference-relative
fields and22,052 common cells, with maximum discrepancy **1.385e-14 K**.
This establishes reference cancellation, not temperature conversion or physical
validation of the absolute reference. A fixed month-specific reference would
also cancel under the same support convention; time-varying or incompatible
references would not automatically do so.

## Partner acknowledgement and independent implementation

The user's project partner supplied the original script and its mathematically
appropriate GSW depth conversion, piecewise-linear trapezoidal integration,
interpolation at H, surface constant extension and per-calendar-month
sum/count climatologies. These methods are acknowledged and independently
implemented in [the array calculations](../src/ssta_model/data/argo_fixed_layer.py).
The original `average_to_H` agrees with the new implementation on controlled,
identically supported profiles.

The original approach is correct **in principle** for a verified temperature
quantity and compatible H/support. Changes required for O01 are independent
source verification, named axes and real month decoding, exact model H and
volume overlaps, independent temperature validity, explicit missing support,
float64 throughout, complete-record fixed support, scientific outputs/tests and
provenance. The original script assumes a January2004 start from array length,
uses nearest-neighbour H, couples validity to salinity and rounds temporary maps
to float32 before subtraction; these choices were not inherited. Its top-level
workflow was never executed and its ten videos were not generated.

## Exact fixed-layer geometry and observation operators

The native H is the unchanged selected
`data/processed/{north,south}_surface_h_era5_bilinear.nc`, the geographically
varying fixed late-winter de Boyer Montégut framework. Native physical areas
use the existing spherical area implementation and radius6371229 m; active
support is checked against the unchanged model geometry. Existing
`native_mapping` identifies each native cell's computational parent.
Summed native active areas and A·H volumes match the frozen V02-R initial
geometry within floating summation precision. Inactive stored volumes remain
NaN; empty aggregation sums are zero, and are compared accordingly.

Native active H ranges **10.2567…1221.185 m North** and
**21.1507…569.496 m South**. Over the Argo overlap, area-weighted H
p01/median/p99 are25.094/108.855/427.473 m. Argo representative H ranges
10.2845…1170.030 m; maximum within-footprint H standard deviation is151.915 m.
No Argo-derived H, partner H, seasonal H, new winter estimate or constant H
was substituted.

Each mapped RG grid point is assigned a one-degree midpoint-bounded analysis
footprint: latitude coverage−65…80° and cyclic longitude. This is an explicit
analysis footprint, not a claim that the gridded product is a direct areal mean
of local observations. Exact spherical overlap fractions multiply the actual
native active cell areas; clipped polar and original ±20° native footprints
are retained. Edge strips can overlap Argo cells centred at±19.5°, so hemisphere
summaries partition by actual model hemisphere rather than discarding those rows.

For primary operator P, each active native overlap i retains local H_i and area a_i:

`P(T) = sum_i[a_i H_i average_to_H_i(T_profile)] / sum_i[a_i H_i]`.

The same mapped Argo profile is assumed horizontally representative throughout
its footprint. It supplies no observed subgrid horizontal temperature structure.
The secondary operator integrates to one representative
`H_effective=sum(a_i H_i)/sum(a_i)` instead. Their distinct order of averaging
is preserved rather than assumed interchangeable.

`native_overlap_geometry.nc` retains target cell, native index, computational
parent, hemisphere, local H, overlap area/volume and applied coarse E3 support.
`model_volume_weights.npz` maps North flattened computational cells followed by
South to Argo footprints, in m³. Shapes/offsets and source hashes are recorded
in `geometry_verification.json`. O02 can compute `W @ model / W.sum(axis=1)`
on the same retained rows without repeating the vertical integration. No model
anomaly trajectory was used to select or evaluate this operator.

## Vertical integration and fixed support

GSW **3.6.19** is an optional documented dependency, pinned to preserve the
project's NumPy1.x environment. [GSW's documented conversion](https://www.teos-10.org/pubs/gsw/html/gsw_z_from_p.html)
is used as `depth=-gsw.z_from_p(pressure_dbar, latitude)`, positive down in m.
Resulting source depths span2.47358…1954.920 m and increase monotonically at
every latitude. Pressure is not treated as depth. Standard GSW default dynamic
height/geopotential is an approximation, as is treating pressure-bin mapped
values as profile values for the requested piecewise-linear integration.

Integration holds the shallowest valid value constant to the surface, then uses
linear segments and an interpolated value at H. Positive H shallower than the
first sample uses the same explicit constant approximation; **zero actual
native contributions require this case**. No local H exceeds the source depth
coordinate. Missing required interpolation endpoints or interior levels reject
the corresponding local layer; missing levels below H do not. No bridging of
missing subsurface samples, deep extrapolation or zero filling is used.

The primary support rule was chosen independently of model agreement: retain a
footprint only if **every original active native overlap is integrable at every
historical month**. This retains the physical layer and weights over time. A
partially available layer is not silently renormalised. Time-varying surface
availability, full-layer availability and available overlap areas/volumes remain
in the dataset for diagnosis. The secondary operator uses identical common
support. E3 is a separate diagnostic, never the primary temperature mask.

| Physical area coverage | Original model area, million km² | Common area, million km² | Common/original |
|---|---:|---:|---:|
| Both modelled hemispheres | 228.207 | 191.619 | 83.9671% |
| North | 88.679 | 65.028 | 73.3298% |
| South | 139.528 | 126.591 | 90.7277% |

The Argo geographic band overlaps214.755 million km²,94.1054% of the original
active model area. Subsequent loss is required source-profile support, not
missing model H: missing H on original active support is zero. Monthly supported
native overlap area is191.648556 million km² throughout the record; rejecting
partially supported footprints reduces this to191.618811 million km². Remaining
time-varying support is therefore zero on the retained product. There are
22,052 common cells and3,969,360 complete monthly samples. Common E3 area is
185.271044 million km², while **6.347767 million km² of active fringe is retained**.
Physical area and volume losses and surface availability are saved explicitly,
not replaced by array-cell fractions.

Finite RG estimates are mapped fields, not direct observations in every cell.
The source supplies neither per-cell float counts nor mapping uncertainties.
The provider warns about sparse early sampling and attraction to its prior;
the mapped finite values alone do not resolve that uncertainty.

## Climatology, diagnostics and sensitivities

The primary reference is the full verified **2004–2018** record, with15 valid
samples per calendar month on common support. The **2008–2018** sensitivity
requires11 per month on its own reference period. Counts outside common support
are zero, never filled temperatures. No trend, spatial mean or variance
normalisation is removed.

Maximum calendar-month residual mean is **1.954e-15 K**; the sensitivity residual
on its own reference is **1.776e-15 K**. The sensitivity's residual need not be
zero over2004–2018; its largest full-record calendar-cell mean is1.04984 K.
The reference-period change shifts anomaly fields by **0.074388 K area-time RMS**.
This is retained as sensitivity, not adjusted away or used to discard2004–2007.

Primary versus representative-H results on identical support are:

| Source-temperature quantity | Area-time/area-calendar RMS |
|---|---:|
| Reference-relative layer temperature | 0.0031010 K |
| Reference-relative calendar climatology | 0.0026307 K |
| Deseasonalised anomaly | **0.00164185 K** |

Area-mean local temporal variance is0.206155 K² primary versus0.206344 K²
secondary; mean absolute local variance difference is0.000217656 K².
The maximum local anomaly difference is **0.195746 K**, November2007 at43.5°N,
57.5°W, where native H spans38.394…74.000 m. Thus representative H is a close
large-area approximation in this record, but localized sensitivity is material.
Recommend the **native-H physical-volume operator** for O02, with the same
static complete-overlap support and a separately retained E3 sensitivity.

Monthly area means, spatial RMS, warm/cold extrema, weighted percentiles, local
temporal variance/std, temporal counts and established geographic regional
series are saved. For example the common-domain mean/RMS are−0.03462/0.25269 K
in January2004 and+0.11785/0.45873 K in December2018. Monthly spatial means were
not forced to zero. These are observational descriptive statistics, not model
validation or EOF skill.

The largest anomalies are **−8.91398 K**, July2017 at40.5°N,48.5°W, and
**+7.76011 K**, April2012 at41.5°N,61.5°W. Both were traced back to finite original
profiles, local H, actual quadrature and the calendar climatology, reproducing
the saved values. Their RG surface mapping limits are2000, not missing sentinels.
They occur in frontal regions; a mapped-product uncertainty claim cannot be
resolved from these files. Source profiles and same-month histories are retained
in `extreme_value_source_checks.json`. No amplitude-dependent clipping, smoothing
or exclusion was applied; O02 should treat these as flagged diagnostics.

## Products, reproduction and verification

Primary data are in
[`data/processed/argo_fixed_layer/argo_fixed_layer_temperature.nc`](../data/processed/argo_fixed_layer/argo_fixed_layer_temperature.nc).
The same directory contains `representative_H_sensitivity.nc` and
`climatology_2008_2018_sensitivity.nc`. Fields, climatologies, geometry and
scientific calculations are float64, with compressed monthly chunks. The full
three-dimensional profile cube is not duplicated.

[Scientific diagnostics and provenance](../runs/scientific_analysis/o01_argo_fixed_layer_observations/)
include five PNG/PDF figure families: geometry/coverage (including authoritative
native H), real reference-relative profiles, seasonal reference-relative
climatologies, anomaly characteristics and operator sensitivity. Profile plots
are actual supplied anomaly profiles, not certified absolute-temperature
stratification. Missing fields are distinguished from zero.

Preparation uses monthly source reads and chunked native quadrature construction;
no full time–pressure source cube is loaded. The successful processing measured
**50.911 s**, including verification, outputs and figures after its initial
preservation check. Later reporting finalization has a separate timing record.
The initial inactive-volume comparison failure and draft reporting corrections
are retained under `preflight_evidence/`. CF metadata finalization changed no
scientific temperature array bytes or timestamps; initial and final hashes are
explicit. Original execution sources/fingerprints remain independent of final
reporting sources. Nothing was rewritten to imply that initial execution used
later reporting code.

Install optional preprocessing dependencies with
`python -m pip install -e '.[observations,visualization,dev]'`. For a new output
area with the supplied inputs and existing verified model geometry, one command
performs source verification, overlaps, integration, climatologies, diagnostics
and figures:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  .venv/bin/python experiments/prepare_o01_argo_fixed_layer.py process
```

Existing products are protected from overwrite. Repeat verification is read-only:

```sh
.venv/bin/python experiments/prepare_o01_argo_fixed_layer.py verify
```

The focused tests cover constant, linear and piecewise profiles, exact and
interpolated H, surface extension, required/unneeded missing samples, invalid H,
deep rejection, varying H, latitude-dependent GSW depth, unequal-volume
aggregation, time continuity, climatology/reference identities, longitude seam,
axis orientation, CF bounds and hemisphere boundary footprints. **17 focused
tests and431 full Python tests pass**, as do Ruff lint/format. The full-suite
third-party Starlette/httpx warning remains; a standalone NetCDF import also
emitted its existing NumPy binary-size warning, with successful numerical and
round-trip tests. No frontend changes require a frontend rebuild.

Read-only preservation checks retain the partner script, raw NetCDF, V02-R,
stopped V02 and all inventoried prior experiments and inputs byte-for-byte.
The sole existing-file source change is the optional GSW dependency declaration
in `pyproject.toml`. New O01 modules extend the current package fingerprint;
this is not a change to an original execution fingerprint. Scientific integrity
uses the original immutable product and archived-source manifests, rather than
pretending the extended package has an old whole-package hash. Large raw and
generated data remain Git ignored.

## Readiness for O02

The source-temperature anomaly products are reproducible and ready for their own
variance/EOF analysis. O01 did not perform that analysis or any model comparison.
The fixed H, physical-volume weights, calendar anomalies and missing-support
handling are verified. **Unconditional acceptance as potential-temperature Θ′
and a physically matched V02-R comparator is withheld** pending resolution of
the source thermodynamic convention. An explicit source-temperature proxy
comparison would require acknowledging that quantity mismatch, not silently
renaming these fields.

Further limitations are early sparse Argo mapping, unknown local sampling/error,
missing polar/marginal coverage, the uniform mapped-profile footprint assumption,
unresolved subgrid horizontal structure, profile/bin and shallow extrapolation
approximations, localized H sensitivity and different historical periods
(Argo2004–2018 versus V02-R1979–1984). Resolving these is a scientific prerequisite
or O02 interpretation issue, not a reason to tune processing against the model.
