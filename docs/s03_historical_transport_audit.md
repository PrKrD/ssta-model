# S03 — Historical transport source and extreme-anomaly audit

> Viewer status after [S05](s05_boundary_consistency.md): the S03 Cesium entry is
> retired. All scientific and sealed display assets remain protected and unchanged.
> The Cesium section records the original publication, not current visibility.

S03 is complete. No unresolved implementation, unit, calendar, replacement or
conservation error was found that invalidates S04. The extreme S02 responses are
consistent with large, persistent prescribed sources, substantial artificial
inflow contributions, and removal of the model's responsive horizontal transport.
The original historical source remains unchanged for the controlled S04 tests.

## Principal location and findings

The May 1983 maximum is at **36.125°N, 73.375°W**, northern computational row
**108**, column **573**, flattened index **78333** (zero based, 720 columns).
The existing MUSCL name `native_index` refers here to this computational-grid
index, not to an original 0.25° ERA5 source index. It is supported, directly
adjacent to a nonzero artificial open face, and outside S01's reconstruction-safe
interior. H=71.49964 m; volume-mean east/north velocity=0.39499/0.30739 m/s;
speed=0.50051 m/s; paired lambda=8.42132e-8 s⁻¹.

| Diagnostic at this location | Value |
|---|---:|
| Equal-month mean historical advection | +1.10769 K/day |
| Temporal standard deviation / RMS | 1.18144 / 1.61950 K/day |
| Minimum / maximum monthly source | −0.90061 / +3.39967 K/day |
| Raw lag-one source correlation | 0.6968 |
| Annual-and-longer share of demeaned source variance | 64.25% |
| Calendar-integrated signed / absolute source contribution | +2015.99 / 2276.10 K |
| Equal-month mean component × total duration | +2022.64 K |
| Time-varying component's calendar integral | −6.65 K |
| Surface damping timescale | 210.58 days |
| Surface plus prognostic-obduction timescale, S02-A | 83.16 days |
| Illustrative mean-source equilibrium, A / C | +92.12 / +233.25 K |

The +2015.99 K integral is the accumulated prescribed contribution **before**
balancing processes, not the realised temperature change. Its strong net drift
is overwhelmingly associated with the nonzero local temporal mean; variable
sources also produce substantial excursions. Mean and time-varying components
are an accounting decomposition, not an assertion that the mean is an error.
Nothing was demeaned, clipped, smoothed or recalibrated.

In May 1983, historical advection supplies **+3.12032 K/day**, or **+96.73 K**
over that month's 31 days before balancing processes. ERA5's local anomaly is
−1.97052 K, while the saved S02-A/C temperatures are +42.0483/+52.1410 K.
At A's endpoint, instantaneous surface damping, prognostic obduction and
horizontal diffusion are −0.19968, −0.30594 and −2.52839 K/day. These are endpoint
rates, not exact local monthly-integrated contributions. The model-derived
advection evaluated on that extreme A state would be **−37.64035 K/day**;
it is a counterfactual snapshot, since prognostic advection was removed in A.
This illustrates the large responsive transport feedback absent from the
observation-prescribed formulation; it does not identify a unique causal share.

## Exact face audit and boundary counterfactual

The audit reuses the unchanged face fluxes, cell volumes and MC face traces. Each
cell's contribution is accumulated as `−F_out * (Theta_face−Theta_cell)/volume`.
Raw face tracer-flux divergence and `D*Theta_cell/volume` are also saved separately.
Their sums reproduce the S01 tendency to maximum absolute errors of
**6.78e-21 K/s north** and **3.39e-21 K/s south**.

At the principal cell in May 1983:

| Face contribution | Outward volume flux (m³/s) | Gradient-form contribution (K/day) |
|---|---:|---:|
| Artificial west inflow | −1,417,581.9 | +2.11529 |
| Shared east face | +1,601,113.4 | 0 |
| Shared meridional face | +829,800.3 | +0.29193 |
| Shared meridional face | −998,297.2 | +0.71310 |

The one artificial inflow accounts for about **67.8%** of the net source that
month. Its prescribed matched-control face temperature is **+1.11280 K**,
compared with −1.97052 K locally and −1.54156 K in the adjacent historical cell.
A counterfactual face average of those two historical cells would be −1.75604 K.
Using historical-consistent boundary averages with the **same operator/topology**
reduces the total instantaneous source to **+1.15218 K/day** in May. Over all
months, its local mean falls from +1.10769 to **+0.35154 K/day** (68.3% smaller).
It remains positive; boundary mismatch is not the whole source.

The original operator uses exterior prescribed tracer values on open inflows;
open outflows use the local tracer, so their gradient-form contributions are
exactly zero. Raw outward tracer export and divergence correction can each be
nonzero even when their gradient-form sum vanishes. Do not equate zero
outflow gradient tendency with zero tracer export.

Internal MC slopes do **not** explicitly use exterior g in this implementation.
They use supported core tracer neighbours, with a zero-slope fallback at missing
stencil neighbours. Changing only g at fixed historical core tracer changed
internal face traces by **exactly zero** in both hemispheres. This separates
direct inflow sensitivity from structural reconstruction/stencil limitations.
It does not remove boundary influence accumulated in evolved model states.
S01's conservative interior mask remains unchanged.

On the complete supported domain:

| Hemisphere | Total source RMS | Direct inflow RMS | Historical-boundary counterfactual RMS | Units |
|---|---:|---:|---:|---|
| North | 0.03191 | 0.02162 | 0.02208 | K/day |
| South | 0.03118 | 0.00901 | 0.02980 | K/day |

RMS components are not additive because of covariance and cancellation.
Calendar-integrated signed prescribed advection energies are +6.532e22 J north
and +3.573e21 J south. Direct inflows account for +6.303e22 and +7.073e21 J;
the southern shared-face contribution is negative, so a signed component fraction
can exceed one. These are source decomposition integrals, not independent
observations of ocean heat transport. The boundary counterfactual is diagnostic
only: no new boundary-condition integration was performed.

## Methods, representative locations and uncertainty

All protected baseline/S02 products and the full-precision S01/S02 analyses were
hash-verified before the audit. Original native active wet-child A H weights
map the preserved ERA5 anomalies onto the original computational grid. The
mapped historical core fields match S01 exactly. The full coarse historical
field is needed only for finite adjacent historical boundary values.

The deterministic location selection includes positive and negative extrema in
both hemispheres, interior extrema, strongest-flow cells whose A/C anomalies
both remain below the illustrative 3 K threshold, and median-amplitude cells in
the boundary-influenced domain. The principal 5×5 computational-index window
is also retained where transport support exists. Locations, tags, coordinates,
H, vector means, paired rates and timescales are in `locations.csv`; all selected
locations have 61-state temperature records and 60 applied-source records.
This selection includes counterexamples to a universal strong-flow explanation.

Exact monthly prescribed sources, original turbulent-PC forcing and Ekman heating
are distinguished from endpoint damping, diffusion, model advection and
prognostic obduction. Instantaneous diffusion is the existing projected
finite-volume operator evaluated on each saved full active model state, including
the original polar reduction. The original simulations did not save local
integrated diffusion/damping/advection budgets. Such budgets are not recovered
from global joule ledgers or invented by multiplying an endpoint by a month.

Temporal means/std/RMS and descriptive correlations weight months equally.
Source integrals use the actual 28–31 day calendar intervals, totalling 1,826
days. The low-frequency diagnostic uses the demeaned equal-month Fourier power
at periods of at least 12 months; seasonal variability is not removed, so this
includes annual power. It is a descriptive frequency split, not a physical
parameter estimate. Calendar-month means retain five samples each.

The illustrative equilibria use `P_mean*tau`, with
`tau_gamma=rho cp H/gamma` and
`tau_local=1/(gamma/(rho cp H)+lambda)` for A. They neglect diffusion, other
forcing and spatial coupling; they are not full-model predictions. Strong
endpoint diffusion is evidence that this omission matters at the principal cell.

The audit independently rechecks source K/s units, source-to-effective-W/m²
conversion, month alignment, replacement of each prognostic term, paired volume
geometry, actual saved heat changes and prescribed source energies. Maximum
relative prescribed-energy discrepancy is **3.24e-16**; maximum recorded monthly
heat residual is **9.03e-12**, below the unchanged 1e-8 tolerance. No nonfinite
active states or unresolved implementation error was identified. Numerical
accounting does not establish physical credibility or full time/space convergence.

## Ranked assessment and S04 decision

1. **Established:** large persistent prescribed input is sufficient to explain
   why accumulation is a serious problem. At the principal point, the five-year
   signed source integral is +2016 K and the local mean is +1.11 K/day.
2. **Established:** artificial matched-control inflow makes a major direct
   contribution. One face supplies +2.12 of +3.12 K/day at the peak month;
   a historical-consistent boundary reduces the mean source by 68.3%.
3. **Strongly supported mechanism:** removing evolving prognostic advection
   removes a potentially large opposing feedback. Its counterfactual endpoint
   value is −37.64 K/day at A's extreme state. A causal partition would require
   an additional controlled integration, which S03 does not perform.
4. **Established, with interpretation limits:** damping alone is slow relative
   to the source, while substantial diffusion balances it at the endpoint.
   These endpoint rates do not determine exact integrated local compensation.
5. **Unresolved:** how accumulated boundary influence, unresolved fronts and the
   surface-to-fixed-layer mismatch divide responsibility across the interior;
   the five-year mean, short intense events and low-frequency variance are not
   independently removable causal effects in this read-only audit.

**S04 gate passed.** The poor physical formulation and boundary dependence are
scientific findings, not an unresolved numerical error. S04 therefore retains
exactly the same historical source and boundary convention and changes only its
specified empirical blend weight. It must not be interpreted as a boundary fix.

## Products and reproduction

Outputs: `runs/scientific_analysis/s03_historical_transport_audit/`:
`{north,south}_audit.nc` (float64 fields, source statistics, cumulative and
counterfactual maps), selected-location/process/face CSVs, source-energy checks,
seven PNG/PDF figure sets and a provenance/preservation gate record.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/audit_s03_historical_transport.py
.venv/bin/python -m pytest tests/test_historical_transport_audit.py tests/test_historical_transport.py -q
```

Existing audit directories are refused. Eight focused tests passed at the S03
gate. All **1,862** recorded protected/source-analysis files were unchanged.
Implementation: [audit](../src/ssta_model/analysis/historical_transport_audit.py),
[figures](../src/ssta_model/analysis/historical_transport_audit_figures.py),
[runner](../experiments/audit_s03_historical_transport.py). No baseline/S01/S02
product or integration was changed or rerun.

## Cesium audit collection

**📌 S03 — Transport Audit** is a protected static collection on the existing
viewer geometry. Its eight fields show historical advection mean/RMS, cumulative
source contribution, direct open-inflow mean, reconstruction-safe interior
fraction, explicit transport coverage, and the maximum absolute S02-A/C viewer
anomalies. There is no monthly playback timeline. Source summaries retain
available supported wet overlap, including partial tiles; coverage distinguishes
partial/unsupported support from physical zero. Maxima are over the 60 original
full-precision viewer aggregates and can differ from raw computational-cell
maxima. All static display fields are derived copies; the audit NetCDFs and
original S02 products remain unchanged. See [S04 viewing instructions](s04_blended_advection.md#cesium).
