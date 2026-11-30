# Fixed mean circulation: native ERA5 offline candidate

**28 November 2026. Status: prepared for critical review, not approved for whole-domain
advection or obduction integration.** No SST simulation was run. The solver, forcing,
air–sea damping, H, active domain, polar-cap treatment, frontend and API are unchanged.

## 1. Deliverables and scientific conclusion

The prepared product is
[mean_circulation_era5_1979_2025.nc](../data/processed/mean_circulation_era5_1979_2025.nc),
with [machine-readable provenance](../data/processed/mean_circulation_era5_1979_2025.manifest.json).
It preserves the full **721×1440, 0.25° ERA5 grid** and stores all numerical
fields in float64, with independent byte-valued masks. The compressed NetCDF is
53,090,675 bytes; its SHA-256 is
`75491b510183ea102b00a9e60b0a2473c32eaae6f344f34ef63f2bba90c21bfd`.
It is Git-ignored and has not been selected by runtime configuration.

The primary wind climatology is **January 1979–December 2025, 564 equally weighted
monthly mean-rate observations**. Geostrophic velocity is independently reconstructed
from the original Maximenko MDT, remapped to native ERA5, then combined with the
**unmodified currently selected bilinear de Boyer H**. Geostrophic subduction is
calculated on the target grid, never interpolated from old subduction outputs.

Complete circulation supports **321,622 active cells**, **179,684,506.98 km²**, or
**78.7375% of existing active-model area**. The remaining 21.2625% stays missing.
The obduction closure produces a shortest timescale of **3.868 days** and a largest
equivalent damping of **3695.98 W m⁻² K⁻¹**, about **230×** the current surface
damping. The code and budget checks pass; geographical incompleteness and extreme
rates prevent declaring the field scientifically ready for unqualified global use.

## 2. Sources, H and unchanged model domain

This preparation follows the [source audit](archive/investigations/partner_circulation_audit.md),
[circulation reconstruction](archive/investigations/circulation_reconstruction.md),
[EOF check](archive/investigations/eof_wind_stress_investigation.md) and
[verified stress chain](archive/investigations/era5_mean_stress_verification.md).

| Input | Identification and use |
|---|---|
| Old-workspace `backend/data/3fa99ca792816ec2a9b65bf822235b4a.nc` | 3,770,364,858 bytes; original 1979–October 2026 monthly observations. Only `avg_iews` / `avg_inss`, January 1979–December 2025, are used. |
| Wind SHA-256 | `7da8a41a9e3878db7abb221e9039e89436cd915d7afe02950146faa5340e8144` |
| Old-workspace `backend/data/Maximenko_dyntopo.nc` | 842,432 bytes; MDOT in centimetres on 0.5° centres, latitude −66.5…77.5°, longitude −180…180° including a duplicated endpoint. |
| MDT SHA-256 | `1395a58e6b7bd2c8c3e3a483099378f9a1df4b9c72db91e41f68d480597df47b` |
| [North H](../data/processed/north_surface_h_era5_bilinear.nc), [south H](../data/processed/south_surface_h_era5_bilinear.nc) | Selected existing fixed late-winter maximum monthly de Boyer Montégut (2023) H; not regenerated, interpolated again, or replaced with Holte. |
| [ERA5 mask](../data/processed/era5_ocean_mask.nc) | Existing `land_fraction < 0.5`, no reclassification or scientific grid change. |
| [Primary configuration](../configs/historical_surface_flux_bilinear_h.toml) | Specifies `era5_bilinear` H and observed January initialization. Existing runtime loaders validate processed checksums, coordinates and original authorized input masks. |
| Primary saved run | Northern/southern `H`, coordinates and `input_valid` are checked exactly against selected runtime inputs including observed-initialization support. No historical fields are integrated or altered. |

The full run manifest records hashes of all processed inputs/configurations and all
partner files before and after the calculation, the source attributes, constants,
software versions, base Git HEAD, implementation fingerprints and independent
connected-region budgets. Base HEAD describes the pre-commit working tree; the
implementation hashes identify the actual preparation and numerical code. The final
completion record binds the saved dataset to the committed implementation.

The MDT's declared Maximenko/Niiler period is 1992–2002. Its sparse local metadata
has a single 1992 time label and FERRET history, not full time bounds. The established
source linkage is the exact legacy velocity reproduction in the previous investigation;
the new calculation uses the source itself with corrected periodic differentiation.
The MDT circulation and 1979–2025 wind climatology are **not coeval means**. Their
combination is an explicit fixed-background diagnostic, not a single-period observed
circulation estimate.

H is stored unchanged at all selected extratropical centres, including its existing
restricted polar-retention values. H remains NaN in the unused tropical band. The
existing active mask is **506,881 cells** (232,211 north / 274,670 south); no additional
finite-H or velocity cell is activated. Inactive ocean cells are distinguished from
land when constructing fluxes.

## 3. Mean stresses, transport and pumping

Actual source metadata confirms forecast mean-rate turbulent stresses, GRIB IDs
**235041/235042**, N m⁻², `dataType=fc`, `stepType=avgad`, monthly `moda` provenance.
Coordinates exactly match native ERA5. There is no division by 86,400, no stress
calculated from mean winds, no EOF reconstruction and no anomaly subtraction.

\[
\bar\tau_x=\frac1{564}\sum_{m=1}^{564}\tau_{x,m},\qquad
\bar\tau_y=\frac1{564}\sum_{m=1}^{564}\tau_{y,m}.
\]

Unique contiguous calendar-month labels are required. Equal-month weighting is
intentional and differs from weighting by elapsed month duration. Source-aligned
121×240 spatial tiles contain only the selected 564 months, about 65.5 MB of float32
input per full tile; the global time cube is never loaded. Accumulation is float64.
Missing monthly support would remain missing. The independently prepared means
match the earlier raw-source 1979–2025 reference arrays **exactly**, both components.

The established constants are R=6,371,000 m, Ω=7.2921×10⁻⁵ s⁻¹,
ρₒ=1025 kg m⁻³ and cₒ=3990 J kg⁻¹ K⁻¹. The unchanged kernel computes

\[
f=2\Omega\sin\phi,\quad
V_{\mathrm{Ek},x}=\frac{\bar\tau_y}{\rho_o f},\quad
V_{\mathrm{Ek},y}=-\frac{\bar\tau_x}{\rho_o f},\quad
w_{\mathrm{Ek}}=\frac{\partial_\lambda V_{\mathrm{Ek},x}+\partial_\phi(V_{\mathrm{Ek},y}\cos\phi)}{R\cos\phi}.
\]

Transport is m² s⁻¹, pumping m s⁻¹ and **positive upward**. Longitude wraps and
latitude derivatives respect descending ERA5 coordinates. Differentiating τ/f
retains the variable-Coriolis contribution; this is not `curl(tau)/(rho f)`.
The inherited transport cutoff is 10≤|latitude|≤85°; no equatorial division or polar
extrapolation is attempted. Pumping loses cutoff-adjacent derivative rows.

Reference pumping requires the centre and four derivative neighbours to be ERA5
ocean (`lsm<0.5`). This guarantees that retained derivatives do not use land stress.
The classification itself is preserved; stencil support is a separate validity mask.
`w_Ek_strict` retains the partner `<0.05` stencil as a diagnostic only. No zero fill
is used around land or missing stencils.

Candidate mixed-layer velocities are \(u_{\mathrm{Ek}}=V_{\mathrm{Ek},x}/H\), \(v_{\mathrm{Ek}}=V_{\mathrm{Ek},y}/H\), requiring finite
transport and positive finite selected H. They are **not** added to `u_geo/v_geo`
for geostrophic subduction and are not instructions to change future advection.
The optional 2005–2020 sensitivity product was not newly constructed; its exact
source/NPZ/pumping verification remains in the preceding report. It does not replace
this primary 1979–2025 climatology.

## 4. Source-derived geostrophic velocity and remapping

The recovered ordinary geostrophic relations are

\[
u=-\frac{g}{Rf}\partial_\phi\eta,\qquad
v=\frac{g}{Rf\cos\phi}\partial_\lambda\eta,
\quad g=9.81\ \mathrm{m\ s^{-2}}.
\]

MDOT is promoted to float64 and converted cm→m. The duplicate +180° endpoint is
removed only after confirming equal source height values/missing masks at the two
endpoints. Longitude derivatives then use a single cyclic seam. The existing latitude
derivative and |latitude|<3° exclusion are retained. Both source-centre height and
required derivative support must be valid. No experimental equatorial spline or
coastal one-sided extension is introduced.

The [tested interpolation](../src/ssta_model/analysis/circulation.py) maps eastward
and northward earth-relative components separately to 0.25° centres. It is periodic,
mask-aware **strict bilinear interpolation**: every source corner with positive
weight must be finite. It does not renormalize across missing velocity corners or
extrapolate latitude. Exact 0.5° source nodes are preserved; quarter-degree midpoint
weights are tested analytically. ERA5 land is subsequently missing. East-component,
north-component and complete-vector masks are all retained, since component derivative
support differs.

This preserves source-supported circulation and exposes gaps rather than fabricating
velocity. The source latitude range alone cannot cover the polar portion of our
model. The model's independent polar-cap treatment is untouched.

## 5. Native-grid conservative geostrophic and total subduction

First form H u and H v on the **target 0.25° grid**. The calculation uses the
existing active cells; inactive open-ocean neighbours remain unknown, not coastline.
For a pair of usable cells, one oriented face transport is shared:

\[
F_e=\tfrac12[(Hu)_P+(Hu)_E]R\Delta\phi,\qquad
F_n=\tfrac12[(Hv)_P+(Hv)_N]R\cos\phi_n\Delta\lambda,
\]
\[
A=R^2\Delta\lambda[\sin\phi_n-\sin\phi_s],\qquad
S_{\mathrm{geo}}=-(F_e-F_w+F_n-F_s)/A.
\]

The [finite-volume kernel](../src/ssta_model/analysis/circulation.py) retains its
previous numerical construction; its only interface addition optionally exposes
actual face fluxes for independent regional budgets. Existing callers/results are
unchanged. Source-latitude rows are used in ascending order for this calculation;
results are restored to the full descending native grid.

Boundary policies are explicit:

- Two valid active ocean transports: their common face flux is averaged once.
- A face touching ERA5-classified physical land: zero normal transport, an explicit
  resolved-grid no-through-land approximation. No claim is made about unresolved
  subgrid coastline dynamics.
- Missing Maximenko velocity, invalid H, inactive ocean, artificial ±20° edges, or
  an open source-latitude edge: unknown face; the adjacent divergence is unsupported.
- Dateline: a shared periodic face, never duplicated or treated as a wall.

There are **331,615** usable active vector/H centres, but **9992** lack enough
known faces, leaving **321,623** finite S_geo values. No unknown boundary flux is
invented. The total then uses only common support:

\[
S_u=S_{\mathrm{geo}}-w_{\mathrm{Ek}}.
\]

One further pumping gap leaves **321,622** total-subduction cells. Positive S_u is
downward export and negative S_u obduction. Both components are saved separately.
Ekman transport is **not** included in the geostrophic horizontal term, so the
explicit Ekman contribution is counted exactly once. No partner total archive is
used as input or authority.

### Conservation and area conventions

The shared-face calculation's supported-subset area integral is
**−25,480,179.395580143 m³ s⁻¹** and its outward boundary transport is
**+25,480,179.395580154 m³ s⁻¹**; residual **1.118×10⁻⁸ m³ s⁻¹**.
There are **41 supported connected regions**, including dateline-connected cells.
Each region's integral is independently compared with its oriented boundary-face
sum. Largest absolute regional residual is **1.378×10⁻⁷ m³ s⁻¹**; every region
passes `abs(residual) <= 1e-7 + 1e-12 * sum(abs(boundary face flux))`.
The scale uses absolute face fluxes, avoiding misleading relative errors when net
flux nearly cancels.

These budgets apply only to the supported subset and its **known** boundary fluxes.
They do not infer a closed global circulation across unsupported gaps.

Circulation geometry uses the established R=6,371,000 m sphere (`cell_area`).
The unchanged model's coverage convention uses R=6,371,229 m (`model_cell_area`).
The latter areas are larger by a factor 1.0000718895. Flux budgets consistently use
circulation areas; every coverage statistic below consistently uses model areas.
Both conventions are stored explicitly. No scientific coordinates or runtime
geometry are modified to hide this small difference.

## 6. Obduction-only closure and dimensions

The new **modelling assumption**, not an observational result, is a stationary
zero-subsurface-anomaly reservoir for obduction:

\[
T_{exchange}=\frac{S_u}{H}(\Theta'-\Theta'_b),\quad
\Theta'_b=\begin{cases}\Theta'& S_u>0\\0&S_u<0\end{cases},
\]
\[
T_{exchange}=-\lambda_{obd}\Theta',\qquad
\lambda_{obd}=\frac{\max(-S_u,0)}{H}.
\]

For positive subduction or zero S_u, lambda is **exactly zero**. Missing S_u or
nonpositive/missing H gives **NaN**, not zero. No temperature tendency is integrated.
This closure erases subsurface anomaly memory; it is not re-emergence, ventilation
history, or an evolving subsurface temperature model.

| Quantity | Stored units | Dimensional check |
|---|---|---|
| Stress | N m⁻² | Original source rate units; no time conversion |
| H u_geo, V_Ek,x / V_Ek,y (stored M_x/M_y) | m² s⁻¹ | Depth × velocity; stress/(rho f) |
| Geostrophic and candidate Ekman velocity | m s⁻¹ | Gradient geostrophy; transport/H |
| w_Ek, S_geo, S_u | m s⁻¹ | Transport divergence, no m/year inputs |
| lambda_obd | s⁻¹ | Downward-negative S_u divided by H |
| gamma_obd | W m⁻² K⁻¹ | rho cp H lambda; comparison only |
| Damping timescale | days / Julian years | 1/lambda only for lambda>0 |

Zero lambda has no finite damping timescale; its timescale is stored as NaN with
that meaning in metadata. The years variable uses the explicit CF-compatible scaled
unit `31557600 s` to define one Julian year unambiguously. Rate data always remain
m s⁻¹; multiplication by 31,557,600 occurs only for reporting/figures.

## 7. Coverage, statistics and physical warnings

All fractions below use existing active area, not total global ocean area. Total
active area is **228,207,064.71 km²**.

| Component / region | Supported cells | Supported area, km² | Active area fraction |
|---|---:|---:|---:|
| Complete velocity vector, global | 331,615 | 184,999,593.80 | 81.0665% |
| Complete velocity vector, north | 113,346 | 63,843,211.56 | 71.9938% |
| Complete velocity vector, south | 218,269 | 121,156,382.24 | 86.8328% |
| Ekman transport, global | 478,081 | 227,284,412.01 | 99.5957% |
| Ekman pumping, global | 465,866 | 223,073,224.28 | 97.7504% |
| S_geo, global | 321,623 | 179,685,155.12 | 78.7378% |
| Complete circulation, global | 321,622 | 179,684,506.98 | 78.7375% |
| Complete circulation, north | 107,836 | 60,916,221.68 | 68.6932% |
| Complete circulation, south | 213,786 | 118,768,285.30 | 85.1213% |

Separate eastward/northward velocity supports are 334,770 / 338,377 active cells;
the manifest includes their exact areas and all northern/southern breakdowns.
High-latitude Maximenko gaps, internal source/coastal gaps, inactive-ocean boundaries
and derivative support determine missing fields. They have not become zeros or a
new active simulation domain.

Finite-cell statistics (unweighted; annual units for readability):

| Field | Minimum | Maximum | Mean | RMS | p1 / median / p99 |
|---|---:|---:|---:|---:|---|
| S_geo, m yr⁻¹ | −28,466.25 | +22,367.60 | −3.424 | 682.228 | −1791.01 / +1.236 / +1722.12 |
| S_u, m yr⁻¹ | −28,519.20 | +22,358.71 | +3.868 | 682.828 | −1816.68 / +23.467 / +1702.24 |
| lambda_obd, s⁻¹ | 0 | 2.99207×10⁻⁶ | 2.93917×10⁻⁸ | 7.77951×10⁻⁸ | 0 / 0 / 3.26043×10⁻⁷ |
| gamma_obd, W m⁻² K⁻¹ | 0 | 3695.984 | 19.334 | 63.575 | 0 / 0 / 235.435 |

On common valid circulation **area**, positive subduction occupies **57.8886%**,
negative obduction **42.1114%**, and exact zero 0%. These area percentages differ
from unweighted cell fractions. There are 140,733 positive-damping cells.

Among positive damping only, timescales have minimum **3.868 days**, p1 **25.878**,
p5 **50.695**, median **308.723**, p95 **4351.944**, p99 **22,221.525 days**.
The long tail reaches about 30.97 million days as lambda approaches zero, so a
mean timescale is not a useful typical value. Timescales below 7/30/365.25 days
occupy 0.002565% / 0.5500% / 22.3672% of all common valid area, respectively;
none is below one day.

Current air–sea gamma is **16.072239642825945 W m⁻² K⁻¹**. Equivalent obduction
damping exceeds it over **21.8021% of common valid area**. Its maximum ratio is
**229.96**; p95 ratio over all valid cells is 6.104. Existing surface-damping
physical timescales over the full active domain have median 314.37 days and minimum
30.21 days, a different population from the positive-obduction subset. No surface
coefficient is recalibrated or changed.

### Extremes, H gradients, boundaries and resolution

The most negative total rate is at **77.25°N, 356.5°E**, H=305.55 m,
S_u=−0.000903719 m s⁻¹. The strongest positive total is **76.5°N, 354.75°E**,
S_u=+0.000708505 m s⁻¹. Maximum lambda occurs nearby at
**77.25°N, 356.25°E**, H=296.73 m, u_geo=−0.0641 and v_geo=−0.1848 m s⁻¹.

At maximum lambda, the resolved H slope is **0.00521 m/m**, about **5.21 m/km**;
at the most negative total it is **5.78 m/km**. Both lie only **two grid cells
from unavailable velocity support**, near the northern source limit, but about
37–38 grid-index distance units from the nearest ERA5 land. These distance indices
are grid-cell diagnostics, not geographic kilometres. Thus these strongest rates
are not explained by a zero-flux face directly on a physical coastline. Strong H
gradients, source-edge velocity differentiation and resolution sensitivity warrant
review even though all retained faces have supported values.

At exact common 0.5° comparison centres, native S_geo differs from the earlier
coarse-grid FV result by RMS **1.74672×10⁻⁶ m s⁻¹** (about **55.12 m yr⁻¹**),
maximum **0.000211280 m s⁻¹** (about **6667.5 m yr⁻¹**), correlation 0.99524.
This is a target-grid operator/resolution and active-boundary comparison; the
native diagnostic was not produced by interpolating that coarse result.
The previous total additionally used 2005–2020 stress: its common-centre total
RMS difference is 1.58282×10⁻⁶ m s⁻¹, and pumping RMS difference
1.61384×10⁻⁷ m s⁻¹. Time-period changes must not be mistaken for numerical errors.

These annual rates are local diagnostic volume export per unit area, not measured
water-parcel descent over one year. Values of tens of kilometres per year and
few-day obduction times nevertheless imply very strong potential tendencies. A
conservative discretization does not establish their physical validity. The assumed
surface current throughout H, sharp maximum-MLD climatology, noncoeval means,
coastal representation and the source's latitude limit need separate scrutiny.
No extrema are clipped, smoothed, replaced or hidden in numerical outputs. Figure
colour saturation does not alter data.

## 8. Validation, artifacts and readiness

[Preparation](../src/ssta_model/data/mean_circulation.py) is independent of the SST
runner. [Analysis](../src/ssta_model/analysis/mean_circulation.py) owns coverage,
statistics and figures. The [thin command](../experiments/prepare_mean_circulation.py)
requires explicit original source paths:

```sh
.venv/bin/python experiments/prepare_mean_circulation.py \
  --wind-source /Users/keisha/Desktop/globetest/backend/data/3fa99ca792816ec2a9b65bf822235b4a.nc \
  --mdt-source /Users/keisha/Desktop/globetest/backend/data/Maximenko_dyntopo.nc
.venv/bin/pytest -q
.venv/bin/ruff check .
```

The command refuses an existing final NetCDF, manifest or diagnostics directory.
Use explicitly different output/diagnostics paths for an independent comparison;
there is no overwrite flag. NetCDF and manifest each publish atomically from
unique same-directory temporary files using exclusive hard links. Generated data,
manifest and [diagnostics](archive/experiment_evidence/runs/mean_circulation_preparation) remain ignored.
No original input or old product is overwritten.

Diagnostic deliverables include [field maps](archive/experiment_evidence/runs/mean_circulation_preparation/circulation_fields.png),
[coverage/damping maps](archive/experiment_evidence/runs/mean_circulation_preparation/coverage_and_damping.png),
[histograms](archive/experiment_evidence/runs/mean_circulation_preparation/histograms.png), `diagnostics.json`
and the final completion-validation record. Full extrema tables and connected
region budgets remain machine-readable. Coverage maps distinguish missing support;
timescale histograms use positive lambda only.

[New controlled tests](../tests/test_mean_circulation.py) and existing circulation
tests check zero stress and geostrophic transport, spherical variable-f transport,
cyclic derivatives, constant-H nondivergent flow, prescribed variable-H gradients,
known shared faces, coastline versus missing ocean, periodic connected regions,
exact source nodes, 0.25° midpoint interpolation, no latitude extrapolation,
subduction signs, obduction-only damping, missing H/S_u, seconds rather than years,
and refusal of existing products. Actual NetCDF validation additionally checks
all field units, dimensions, H/domain identity, rate identities, nonnegativity,
zero positive-subduction damping and input hashes. All existing tests remain required.

Final verification: **112 Python tests passed**, including the existing scientific
solver tests and new controlled preparation tests; **Ruff passed**. All original
input and numerical-implementation fingerprints match the run manifest.

**Numerical readiness:** passed for the prepared candidate and its supported
subsets. **Scientific readiness for global runtime use: not passed.** Blocking
issues are incomplete circulation on the unchanged active domain, extreme
source-edge/H-gradient rates, and the unvalidated stationary zero-reservoir closure.
A future regional experiment would first need an explicit supported domain/boundary
plan and sensitivity review of these rates; this task makes no such domain change.
Monthly advection or obduction integration must not be inferred from passing the
existing implicit-diffusion tests. The empirical effective surface damping may also
overlap processes represented by the proposed closure; potential double counting
requires assessment before adding another tendency. No new solver term or
historical simulation is authorized by this candidate dataset.

The [notation reference](notation.md) maps mean transport components to unchanged
`M_x` and `M_y` dataset identifiers. Native subduction is a diagnostic; the paired
coarse model exchange is a separate mass-budget approximation.
