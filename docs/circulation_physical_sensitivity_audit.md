# Mean-circulation physical sensitivity and advection readiness

**28 November 2026. Read-only audit of the prepared product.** No advection,
obduction, source-data preparation or SST integration was implemented or run.
No scientific dataset, model configuration, H, forcing, mask, damping, diffusion,
frontend or API was changed.

## 1. Executive summary and verdicts

The [candidate](../data/processed/mean_circulation_era5_1979_2025.nc) passes its
provenance, dimension, H/domain and algebraic checks. Its strongest negative and
positive geostrophic rates are primarily **transport across sharp H gradients**,
not Ekman pumping. At the most negative location, the point H-gradient contribution
is −27,328 m/year, velocity-divergence contribution −1158, finite-volume product-rule
residual +20, and Ekman contribution −53. This reconstructs the approximately
−28,519 m/year total without assuming a discrete product rule.

The very largest rates are concentrated and sensitive to the northern source edge.
They are **not all confined to invalid stencils**: 73.2% of the area with
|S_geo|>5000 m/year and 53.3% of the area above 10,000 m/year survives a four-ring
interior exclusion. Even eight rings retain rates −9374…+16,983 m/year.
These may reflect strong mean-flow/depth-gradient transport, but their magnitudes
are not independently observed export rates or a validated thermal closure.

Obduction damping is a broader concern than a few outliers. Its area-weighted
mean equivalent gamma is **16.29 W m⁻² K⁻¹**, with p95 **84.49** and maximum
**3695.98**. It exceeds existing gamma over **21.80% of valid area**; **5.154%**
has a damping time below 90 days. Removing boundary rings reduces maxima much
more than it changes this broad excess. The stationary zero-subsurface-anomaly
closure remains an assumption requiring a separate experiment.

**Advection readiness:** enough data exist for a controlled, explicitly bounded
regional implementation; not for an unchanged full-global-domain experiment.
Combined velocity covers **81.0665% of active area**, including **9993 cells not
supporting total subduction**. Advection must not inherit the total-subduction mask.
A single explicit monthly step is unsuitable: maximum 31-day crossing CFL is
**108.09**, and the known-face inflow CFL is **90.49**.

**Recommended next implementation:** shared-face, donor-cell/upwind temperature
advection with an exact discrete transport-divergence correction, explicit
subcycling and constant-tracer tests. Use a supported regional domain with an
exterior velocity halo and prescribed inflow temperature for the first paired
physical experiment. Boundary choices must be explicit before running it.

**Obduction readiness:** not approved for unqualified runtime use. Defer it until
after advection-only validation, review the source-edge rates and the reservoir
closure, and assess overlap with empirical surface damping. No coefficient has
been clipped or substituted here.

## 2. Evidence, notes and dataset verification

This audit reads the saved candidate and [manifest](../data/processed/mean_circulation_era5_1979_2025.manifest.json),
[preparation report](mean_circulation_preparation.md),
[earlier reconstruction](archive/investigations/circulation_reconstruction.md),
[stress verification](archive/investigations/era5_mean_stress_verification.md), and current
[numerical model](surface_flux_model.md), [architecture](architecture.md),
[input boundary](../src/ssta_model/data/runtime.py) and
[historical timing](../src/ssta_model/core/simulation.py).

No updated Czaja notes file was found in the repository, old project workspace,
or the targeted Desktop PDF/document search. An unrestricted claim about every
local folder is not made. The repository cites notes dated 25 November 2026;
this audit uses the **equations supplied in the task** as the updated specification,
including v=v_geo+V_Ek/H. A copy of the updated notes is still useful for checking
context and qualifications; no missing text or equation number is invented.
That statement records the original audit search. The subsequent
[notation check](notation.md) directly inspected the 25 November PDF; it
standardises symbols without revising these saved numerical findings.

Verified from the actual saved product:

- Full native 721×1440 grid: latitude 90…−90°, longitude 0…359.75°E, 0.25° spacing.
- Dataset SHA-256 remains
  `75491b510183ea102b00a9e60b0a2473c32eaae6f344f34ef63f2bba90c21bfd`, matching
  the preparation manifest. Every source hash recorded there was checked again.
- Selected northern/southern bilinear H equals the processed H **exactly**, including
  NaNs; saved model-active masks equal primary-run masks exactly. Active cells
  remain 506,881. No circulation-supported cell is newly activated.
- Stress units N m⁻²; transport m² s⁻¹; velocities, pumping and subduction m s⁻¹;
  lambda s⁻¹; equivalent gamma W m⁻² K⁻¹. Annual rates below are **display conversions**,
  using 31,557,600 s/year, never inputs to the physical diagnostics.
- Saved stresses reproduce pumping with the unchanged kernel **exactly**, using
  the reference <0.5 stencil. Saved Ekman velocities equal transport/H, total
  subduction equals S_geo−w_Ek, and lambda equals max(−S_u,0)/H exactly.
- Missing components remain missing; zero lambda exists only at supported
  nonnegative S_u. Zero lambda has no finite damping timescale.
- Physical land uses the explicit zero-normal-flux approximation in the prepared
  geostrophic FV calculation. Inactive ocean, missing velocity and artificial
  source/domain edges are unknown boundaries, not zero-filled land.

Wind is a 564-month **1979–2025 equal-month** mean of forecast mean-rate stress;
MDT velocity is the declared **1992–2002** Maximenko mean with sparse original time
metadata; fixed H is the selected maximum-month de Boyer climatology. These are
noncoeval fixed backgrounds. The exact source chain is established, not their
joint physical representativeness.

Coverage/weighted statistics use unchanged model cell areas (radius 6,371,229 m).
Spherical circulation derivatives and inherited face geometry use radius
6,371,000 m. Face CFLs below divide by the **model** H×area mass, so that future
model mass is not silently replaced. This small area-convention difference is
explicit; coordinates and runtime geometry remain unchanged.

## 3. Geostrophic subduction decomposition

For latitude phi, longitude lambda and Earth-relative east/north velocities,

\[
A_H=-\left[\frac{u}{R\cos\phi}\partial_\lambda H+
\frac{v}{R}\partial_\phi H\right],\qquad
A_D=-\frac{H}{R\cos\phi}
\left[\partial_\lambda u+\partial_\phi(v\cos\phi)\right].
\]

The continuous equation is S_geo=A_H+A_D. The diagnostic uses centred cyclic
longitude and coordinate-aware latitude point derivatives. Its point flux form
is P=−div_point(Hv). The authoritative result remains FV=−div_FV(Hv), based on
actual shared faces. Two **measured**, generally nonzero residuals are retained:

\[
R_{point}=P-A_H-A_D,\qquad R_{FV}=FV-A_H-A_D.
\]

Neither point decomposition is presented as an exact FV identity. The difference
FV−P isolates the metric/face-versus-point operator difference more directly.
No H smoothing is applied.

Area-weighted statistics on the common supported comparison (321,622 cells;
179,684,506.98 km²) are:

| Component, m/year | Minimum | Maximum | Area mean | Area RMS |
|---|---:|---:|---:|---:|
| −v_geo·grad H | −27,328.49 | +24,378.32 | −2.338 | 476.967 |
| −H div v_geo | −10,665.20 | +9812.00 | −2.201 | 319.657 |
| Sum of point contributions | −28,486.40 | +23,317.48 | −4.539 | 565.578 |
| Point flux divergence P | −28,434.80 | +22,350.34 | −4.516 | 561.933 |
| Authoritative FV S_geo | −28,466.25 | +22,367.60 | −4.517 | 561.967 |
| −w_Ek | −636.27 | +440.18 | +13.419 | 36.682 |
| Total S_u | −28,519.20 | +22,358.71 | +8.902 | 563.078 |
| Point product-rule residual | −3142.67 | +1532.63 | +0.0229 | 28.456 |
| FV decomposition residual | −3175.30 | +1456.85 | +0.0217 | 28.216 |
| FV−point flux | −97.81 | +72.61 | −0.00118 | 1.530 |

Weighted means/RMS differ from the previous preparation's **unweighted** cell
statistics; this is not a change to the dataset. Quantiles are inverse empirical
area-CDF values, not interpolated cell-count percentiles. Both minimum and maximum
always remain raw, unweighted extrema.

### Largest rates and physical associations

| Location | H | A_H | A_D | R_FV | S_geo | −w_Ek | S_u |
|---|---:|---:|---:|---:|---:|---:|---:|
| 77.25°N, 356.5°E | 305.55 m | −27,328 | −1158 | +20 | −28,466 | −53 | −28,519 |
| 76.5°N, 354.75°E | 406.70 m | +23,205 | +112 | −950 | +22,368 | −9 | +22,359 |

Rates in this table are m/year. At the negative extreme, geostrophic speed is
about 0.186 m/s, not an extreme global speed. At the positive extreme it is
about 0.162 m/s. Large H gradients dominate these particular extrema. The earlier
preparation measured H slopes of about 5–6 m/km at the strongest northern obduction
points and placed them two grid cells from missing velocity support, but roughly
37–38 grid-index distance units from land. They are not simply no-flow coastline
faces. The source's northern velocity limit and one-sided source-edge latitude
differentiation still make them sensitive locations.

Velocity-divergence contributions are independently substantial elsewhere: their
area RMS is 320 m/year and raw extrema exceed ±9800. High-latitude cos(phi)
metrics amplify longitudinal derivatives; they are physically required, not a
reason to remove the metric. The source ends at 77.5°N, and neither derivative
calculation approaches a pole. The equatorial singularity is outside the active
domain. Ekman pumping affects signs and moderate rates, but does not generate the
±20–28 km/year geostrophic extremes.

Local volume convergence per unit area need not equal a parcel's annual vertical
displacement. Nevertheless, translating these rates directly into strong thermal
exchange demands an independent closure argument. Conservation alone cannot supply
that argument.

## 4. Boundary, source-edge and resolution sensitivity

Interior masks are explicitly defined: start from **active cells with complete
geostrophic vectors and H**; repeatedly require all four face neighbours, wrapping
longitude. No diagonal bridge crosses missing cells. “Interior N” means N such
erosions. The statistics retain the original field values on each subset; this
is **not recomputing fluxes with new impermeable boundaries**. Thus the test isolates
where extremes occur, without inventing a correction to the candidate.

| Diagnostic subset | Retained area, million km² | S_geo min / max, m/year | Area RMS |
|---|---:|---|---:|
| Full common support | 179.685 | −28,466 / +22,368 | 561.97 |
| Interior 1 | 179.685 | −28,466 / +22,368 | 561.97 |
| Interior 2 | 175.319 | −21,450 / +22,368 | 546.34 |
| Interior 4 | 167.088 | −14,643 / +22,115 | 524.97 |
| Interior 8 | 151.961 | −9374 / +16,983 | 493.42 |
| Exclude 2° at both source latitude limits | 179.079 | −18,035 / +18,609 | 531.88 |
| Exclude 5° at both source latitude limits | 175.899 | −18,035 / +18,609 | 515.70 |

Interior 1 changes nothing because the prepared FV already requires neighbouring
transport support. Source-edge exclusions retain −64.5<latitude<75.5° and
−61.5<latitude<72.5°, respectively; they are diagnostic latitude cuts, not
modified model masks. A cell-ring distance is not an isotropic physical distance
on a latitude/longitude grid.

After eight rings the positive maximum moves to **55°N, 306.75°E** and the
negative maximum is **75.5°N, 1.25°E**. With the 5° source-edge exclusion the
remaining extremes are near **56.25°N, 303°E** and **54.75°N, 304.75°E**, in the
northwest Atlantic. Large rates therefore persist away from the northern source
limit and are not all one anomalous row.

| Tail of abs(S_geo) | Fraction of common area | Tail area north of 75°N | Tail area surviving interior 4 |
|---|---:|---:|---:|
| >1000 m/year | 4.7260% | 1.0680% | 90.4576% |
| >5000 m/year | 0.11827% | 18.2619% | 73.2351% |
| >10,000 m/year | 0.02786% | 37.2153% | 53.2828% |

The worst tail is geographically small, but removing it does not remove the
broader several-hundred-to-thousand m/year distribution. These associations
support sensitivity concerns, not a blanket classification of every large value
as an error.

### Matched 0.5° calculation and point derivatives

A diagnostic 0.5° FV calculation uses exact subsampled native H/u/v, the same
active/ocean policies and **the same 1979–2025 wind** for associated total/damping
comparisons. It recomputes divergence on that coarser geometry; it does not
interpolate saved subduction. It also agrees with the existing earlier 0.5°
geostrophic diagnostic to roundoff: RMS 1.38×10⁻¹¹ m/year.

On 80,092 common comparison centres, area RMS S_geo is **453.93 native versus
445.63 coarse m/year**. The native-minus-coarse RMS is **48.36**, range
−1608.10…+6667.49 m/year. Both operands use the same coarse-cell area weights.
These are paired-centre comparisons, not the full native population.

The quarter-degree maxima at latitude 77.25° or longitude 354.75° are absent
from the selected half-degree sampling phase. The coarse result's smaller
maximum cannot therefore be interpreted as resolution convergence or a proven
correction. Matched damping comparisons in section 5 explicitly avoid this
population error.

On full native common support, switching FV to a consistent point **flux**
divergence changes S_geo by area RMS only **1.53 m/year**. The larger 28.22
m/year decomposition residual is mainly the discrete product-rule issue, not
proof that FV is incorrect. No smoothing experiment or production replacement
was needed to establish these distinctions.

## 5. Obduction damping: area-weighted assessment

The existing proposed closure is Theta_b'=0 during obduction, giving
lambda=max(−S_u,0)/H and an exchange tendency −lambda Theta'. Positive subduction
has zero damping; missing support is never zero damping. The field is an assumed
stationary anomaly reservoir, not an observed subsurface temperature or memory
model. No coefficient is changed here.

On all 321,622 valid cells, obduction occupies **42.1114% of valid area**:

| Quantity | Area mean | Area RMS | p50 | p95 | p99 | Raw maximum |
|---|---:|---:|---:|---:|---:|---:|
| lambda, s⁻¹ | 2.6461×10⁻⁸ | 7.1336×10⁻⁸ | 0 | 1.3093×10⁻⁷ | 3.0327×10⁻⁷ | 2.9921×10⁻⁶ |
| Equivalent gamma, W m⁻² K⁻¹ | 16.287 | 52.258 | 0 | 84.495 | 208.639 | 3695.984 |

Among positive damping only (140,733 cells), area-weighted timescale median is
**331.03 days**, p1 **26.90**, p5 **53.99**, p95 **4705.03**, p99 **24,106.83**;
raw minimum is **3.868 days**. Near-zero damping creates an extremely long tail,
so mean timescale is not a good description of a typical location. Zero lambda
has an infinite mathematical timescale represented by NaN, not a finite value.

Fractions below use **all common valid area**, including zero-damping cells:

| Diagnostic | Fraction |
|---|---:|
| gamma_obd > current gamma=16.072239642825945 | 21.8021% |
| Positive damping timescale <7 days | 0.002565% |
| <30 days | 0.5500% |
| <90 days | 5.1540% |
| <365 days | 22.3587% |

The few-day extrema are localized, but a coefficient stronger than current
surface damping affects a substantial area. Maximum lambda/gamma hotspots
are in the northern high-gradient region identified above.

| Diagnostic subset | Maximum gamma | Minimum positive time, days | Area with gamma > surface gamma |
|---|---:|---:|---:|
| All valid | 3695.98 | 3.868 | 21.802% |
| Interior 2 | 2786.96 | 5.745 | 21.693% |
| Interior 4 | 1904.43 | 7.116 | 21.569% |
| Interior 8 | 1218.52 | 7.116 | 21.466% |
| Exclude both 5° source edges | 2341.02 | 5.076 | 21.401% |
| Consistent native point-flux alternative | 3691.91 | 3.872 | 21.802% |

Gamma units are W m⁻² K⁻¹. Boundary exclusions change denominators, which are
recorded in the JSON; they are sensitivity views, not approved masks or filters.
The point-versus-FV switch barely changes broad damping statistics. At common
half-degree comparison centres, native versus coarse equivalent-gamma RMS is
**41.66 versus 41.23**, excess-surface-gamma area **14.479% versus 14.482%**,
and minimum time **8.048 versus 7.493 days**. Coarsening does not uniformly weaken
the coefficient when comparisons use the same locations. Comparing the full
native maximum with only coarse nodes would obscure this.

Current surface gamma is an empirically estimated effective coefficient. Its
estimator may include correlations arising from ocean-driven anomaly evolution
or atmospheric covariability; it is not established here as a process-pure
quantity independent of this ocean closure. Adding another equivalent damping
could overlap inferred effects. Conversely, a flux–SST feedback estimate is not
automatically identical to ocean export damping. Review the estimator and run
separate B/C experiments before diagnosing overlap; do not subtract, recalibrate
or clip gamma merely because the numbers are similar.

An implicit damping update could be numerically stable for a 3.9-day timescale
while a monthly output badly resolves its response. Stability would not validate
the reservoir assumption or the coefficient. This is a separate later experiment.

## 6. Advection support and connected geometry

The next temperature tendency is

\[
-\mathbf v\cdot\nabla_h\Theta',\qquad
\mathbf v=\mathbf v_{\mathrm{geo}}+\mathbf V_{\mathrm{Ek}}/H,
\]

with units **K/s**. Available **centre velocities and H**, not valid S_u, define
the starting data mask. An actual discretization then needs its own face and
boundary support. This separates data availability from a solved boundary problem.

| Candidate | Active cells with complete centre data | Supported area, million km² | Active-area fraction | Connected regions |
|---|---:|---:|---:|---:|
| Geostrophic alone | 331,615 | 184.9996 | 81.0665% | 60 |
| Ekman alone | 478,081 | 227.2844 | 99.5957% | 97 |
| Combined | 331,615 | 184.9996 | 81.0665% | 60 |
| Total-subduction support, for comparison | 321,622 | 179.6845 | 78.7375% | Separate diagnostic mask |

Complete Ekman velocity is available wherever the combined geostrophic vector
is available, so their intersection does not lose centres. **9993 geostrophic/
combined centres** and **156,459 Ekman centres** have usable velocity data despite
missing S_u. Requiring valid total subduction would unnecessarily remove them.

With the current strict *known-face* construction, geostrophic/combined divergence
is available at **321,623** centres and Ekman at **470,454**. These are not the
only possible advection operator masks: inflow/outflow treatment can differ, but
missing faces cannot simply be called coastlines to retain more cells.

The largest geostrophic/combined component has **218,244 cells**, 65.483% of its
supported area; it is the large southern connected region. Ekman's largest has
274,633 cells, 61.382% of its supported area. Remaining components include the
other hemisphere and disconnected coastal/source fragments. Component labeling
uses four-face adjacency and merges the dateline explicitly.

Combined support has **2 owned faces next to land**, **1896 next to inactive ocean**,
and **10,086 next to missing active-ocean velocity**, of which **149** directly
cross the original MDT latitude limits. These are not equivalent boundaries.
Source-interpolation holes and near-coast gaps account for many more missing
faces than the immediate latitude-limit crossing count. Ekman support additionally
has a northern f-cutoff boundary; its latitude cutoff is not a Maximenko boundary.

## 7. Monthly timestep, CFL and numerical methods

The current core advances exact Gregorian month intervals, February 1979 through
October 2026 after observed January initialization: **28, 29, 30 or 31 days**,
not a fixed 30-day step. For directional centre-crossing estimates this audit uses

\[
C=\Delta t\left(\frac{|u|}{R\cos\phi\,\Delta\lambda}
+\frac{|v|}{R\Delta\phi}\right).
\]

Both contributions are dimensionless. Pole singularities are never assigned finite
CFL; none has complete prepared velocity support. The 31-day distribution bounds
all existing monthly durations; 28-day values are 28/31 of it.

| Velocity | Area median C31 | p95 | p99 | Maximum | Max C28 | Substeps for centre estimate C≤0.8 |
|---|---:|---:|---:|---:|---:|---:|
| Geostrophic | 4.717 | 24.264 | 39.629 | 108.443 | 97.949 | 136 |
| Ekman | 0.771 | 2.824 | 4.602 | 21.078 | 19.038 | 27 |
| Combined | 4.789 | 24.422 | 39.621 | 108.090 | 97.629 | 136 |

The combined maximum is at **35°S, 25.5°E**, u=−0.6927, v=−0.2762 m/s, H=42.65 m,
in the strong southern African boundary-current region. Ekman's maximum is at
**20.75°N, 203.5°E**, u=−0.03155, v=+0.18502 m/s, H=53.66 m. Neither is the
northern subduction maximum: transport-speed and divergence extremes are distinct.

For the constant-preserving donor-cell form proposed below, the relevant monotonic
forward-Euler bound is the **sum of inward face transports divided by H×model area**.
On currently known faces its maximum 31-day values are **90.857 / 13.561 / 90.493**
for geostrophic/Ekman/combined, implying **114 / 17 / 114** substeps at target 0.8.
The precise future timestep must be recomputed on the final boundary policy and
actual face coefficients; these estimates do not authorize unknown boundary fluxes.
The more conservative combined centre-crossing estimate gives maximum substep
about **5.51 hours**. A one-hour substep has maximum centre C≈0.1453.

| Approach | Assessment for this model |
|---|---|
| Explicit donor-cell shared faces + subcycling | Simple, monotone under its face bound, inexpensive local/vectorized operations, transparent paired flux/budget diagnostics. First-order numerical diffusion must be measured. Recommended first implementation. |
| Conservative face-flux discretization alone | Essential shared accounting, but insufficient: its divergence correction is needed to represent **advection of temperature alone** with divergent H v. |
| Higher-order limited face reconstruction | Can reduce smearing, but requires stronger limiter, multidimensional, constant-field and boundary tests. A later refinement after donor-cell reference/convergence checks. |
| Implicit upwind advection | Can remove the explicit stability bound, but large Courant numbers remain inaccurate/diffusive. The matrix is generally nonsymmetric; existing SPD diffusion CG cannot simply be reused. A distinct nonsymmetric solve/preconditioner adds complexity. Not the first choice. |

The trade-offs between transport schemes and tracer conservation, diffusion and
dispersion are illustrated in [MITgcm's tracer tutorial](https://mitgcm.readthedocs.io/en/latest/examples/advection_in_gyre/advection_in_gyre.html).
The upwind domain-of-dependence/CFL requirement is explained in the
[authors' numerical-computation text](https://tobydriscoll.net/fnc-julia/advection/upwind.html).
Our specific mask, correction and timestep recommendations are derived here,
not imported wholesale from either model.

A **one-dimensional modified-equation scale**, not a calibrated 2-D diffusivity,
was evaluated as |u| dx(1−C_x)/2 (and meridional analogue) using 136 equal substeps
in a 31-day interval. Taking the larger directional estimate gives area median
**347 m²/s**, p95 **1205**, p99 **2105**, maximum **4879**; it exceeds existing
kappa=1000 over about **7.97%** of available combined area. This warns that a
stable first-order scheme can add mixing comparable to the physical diffusion.
The estimate omits multidimensional/variable-H details; convergence and tracer
translation tests, not this number alone, must quantify actual numerical diffusion.

## 8. Temperature-budget consistency and later coordination

For fixed H the **advective** temperature operator is

\[
-\mathbf v\cdot\nabla\Theta'
=-\frac1H\nabla\cdot(H\mathbf v\Theta')
+\frac{\Theta'}H\nabla\cdot(H\mathbf v).
\]

Let 𝒱_i=H_i A_i, F_if be outward oriented volume transport (m³/s),
D_i=sum_f F_if, and Theta_up,f the donor temperature. A consistent prospective
semi-discrete form is

\[
\mathcal V_i\dot\Theta'_i=-\sum_f F_{if}\Theta'_{up,f}+\Theta'_i D_i
=-\sum_f F_{if}(\Theta'_{up,f}-\Theta'_i).
\]

The latter difference form preserves a uniform anomaly directly, without subtracting
two large flux divergences. The displayed content tendency has K m³/s units;
dividing by 𝒱_i gives the temperature tendency in K/s. For an outflow face the donor is the
cell itself, giving zero difference; inflow faces give nonnegative neighbour weights
for forward Euler. The stability bound is dt sum_in |F|/𝒱_i≤1. The proposed 0.8
margin is a **recommended numerical target**, not a newly installed parameter.
No tracer update or this advection operator has been implemented in this audit.

Using only −div(HvTheta)/H would spuriously change a uniform anomaly by
−Theta div(Hv)/H. Calling that extra tendency “subduction” inside an advection-only
experiment would violate the chosen experiment separation. The correction must use
the **same face transports, boundary policy and areas** as the temperature flux.
It must not be independently interpolated from the stored S_u field.

Pure advective-temperature form is not generally a globally conservative HTheta
operator when div(Hv)≠0. Its correct integrated budget is boundary tracer flux plus
sum_i Theta_i D_i; a test demanding zero total HTheta change for every divergent
velocity would test the wrong equation. Pairwise fluxes remain conservative; the
explicit correction is a documented source term. With nondivergent transports and
closed boundaries, ordinary volume-weighted tracer conservation is recovered.

For consistent future faces, div(Hv_total)=div(Hv_geo)+div(V_Ek) and its negative
would define a matching S_u. The prepared product mixes FV geostrophic divergence
with the validated **point** Ekman pumping. Recomputing a combined FV transport
divergence from the saved velocities gives `div_FV(Hv_total)+saved_S_u` with area
RMS **0.00718 m/year**, range **−0.415…+0.414** on common support. This is small
physically but **not an exact discrete continuity identity**. The audit leaves it
unchanged. A later coordinated advection/obduction experiment must document a
common discrete transport/vertical-exchange identity, rather than copying this
small residual into a constant-tracer error.

Continuously, D/(HA)=−S_u/H for matched transports. Adding the later exchange
S_u(Theta−Theta_b)/H cancels the corresponding Theta continuity contribution,
leaving the appropriate reservoir term in the combined flux budget. This algebra
helps coordinate D with the later closure; it does **not** justify omitting the
correction in B or adding exchange twice. B and C must remain distinct tests.

## 9. Boundary policy and first advection-only experiment

Physical land supports no-normal-flow at the resolved coastline; this is an
explicit grid-scale approximation. Missing open-ocean velocity does not establish
that condition. A source-latitude cutoff, a ±20° model edge or inactive ocean hole
has no physical wall. Dateline faces must share one periodic transport. For open
boundaries, inflow needs external temperature and known normal velocity; outflow
uses the interior donor. Boundary heat flux must be diagnosed.

A full-global satisfactory policy is not established: 18.93% of active area lacks
combined centre velocity, and remaining components have thousands of artificial
boundaries. Zeroing every unknown normal flow would alter circulation pathways and
residence times. More stencil erosion merely moves an artificial boundary; it does
not make that boundary physical.

### Concrete limited-domain review candidate

The 45–60°S belt lies inside the MDT latitude limits, preserves cyclic longitude,
and avoids the northern source-edge hotspot. Its latitude cuts are still open-ocean
boundaries requiring a model, not natural walls.

The largest connected combined-velocity patch within **45–60°S** has 84,765 cells,
39.698 million km², but 760 faces touch missing velocity and 2628 cross the chosen
regional cut. That raw patch is not immediately executable with an honest open
boundary policy.

Taking its largest component after requiring a **two-cell fully supported exterior
velocity halo** gives **83,493 cells**, **39.115 million km²**, one periodic-connected
region. It has **3550 regional-cut faces**, zero faces adjacent to missing velocity,
zero adjacent to inactive ocean, and zero direct physical-land faces. Every proposed
cut therefore has known velocities on both sides; the halo is a diagnostic mask,
not an approved new model domain. Maximum 31-day centre CFL is **72.865**, implying
about **92** centre-bound substeps at target 0.8.

**Recommended physical boundary plan:** evaluate shared face transport using the
retained velocity/H halo, prescribe inflow anomaly from a documented external
control trajectory, and use interior donor temperature on outflow. The existing
full-control monthly initial/end states could supply an interpolated baseline
reservoir, with exact time association and initialization specified. This is a
limited perturbation experiment with a prescribed exterior, not a coupled global
circulation or observational assimilation. Its accuracy and budget require tests.
This boundary trajectory/interpolation is a future choice to approve and implement,
not an input created here.

An impermeable regional box is acceptable only as an explicitly artificial numerical
sensitivity test, not a physical remedy for unknown currents. Results should be
checked against a larger/shifted domain and an alternative boundary trajectory;
exclude a predeclared boundary buffer from central skill interpretation. No regional
boundary model or historical run was implemented in this task.

### Paired control design

1. Freeze the halo-supported regional mask **before** inspecting SST skill. Both
   control and advection experiments use precisely that same mask, H, January
   initial anomaly, coordinates, atmospheric coefficients/PC sequence, gamma,
   diffusivity and output timestamps.
2. Rerun a **restricted-domain control** in the future. The existing full-domain
   baseline cannot substitute: restricting diffusion changes its graph and boundary
   exchanges. Apply the identical diffusion boundary policy to both restricted runs.
3. The currently implemented forcing is a deterministic reconstruction of **saved
   historical PCs**, not a newly sampled stochastic generator. Preserve that exact
   realization. If a later stochastic experiment is chosen, pair identical draws
   and seeds; do not introduce a generator in this migration.
4. Add only the mean geostrophic-plus-Ekman advective temperature term in B, with
   its prescribed advection boundary data. No obduction damping is active in B.
5. Start with the fixed January 1979–December 1980 pilot and inspect substep/budget
   convergence before proposing a full historical comparison. This is a proposed
   experiment definition, not a changed configuration or a run performed here.
6. Retain monthly output labels and exclude initialized January from integrated
   skill. Compare restricted B versus its restricted control and ERA5 on the same
   finite support, with regional/area-weighted error and variance diagnostics.
   Separate numerical convergence from whether advection improves retrospective skill.

## 10. Implementation gates, later experiment order and reproducibility

Before the next solver implementation, agree the restricted-domain and boundary
trajectory policy, numerical face/mass convention, and exact budget correction.
Then require controlled tests for constant tracer under **divergent** H v, zero
velocity with exact baseline recovery, translating smooth and sharp anomalies,
periodic seam transport, changing H, open inflow/outflow, resolved coast versus
inactive ocean, no new extrema, and all source-edge/mask cases. Verify dt/dx
convergence, subcycle sensitivity, numerical diffusion, and the integrated budget
including the correction and boundary fluxes. A nondivergent closed tracer must
conserve volume-weighted content; a divergent case must satisfy its appropriate
corrected budget. Test monthly output/time-bound consistency and splitting order.

An initial split approach can retain the existing monthly backward-Euler
surface/diffusion solve with subcycled advection, provided both orders and timestep
refinement are tested and zero advection recovers that solver exactly. The existing
SPD/CG diffusion validation is not evidence that a new nonsymmetric advection
system or monthly explicit step is stable or accurate.

The decided experiment order remains:

- **A:** existing baseline; a matched restricted A is also needed for regional B/C.
- **B:** advection only, same control inputs, no obduction.
- **C:** obduction only after B validation, no advection, with independently approved
  domain/coefficient/closure policy. No clipping is authorized by this audit.
- **D:** combined advection and obduction only after B and C, with coordinated
  discrete transports, reservoir exchange and budget accounting.

**Advection verdict:** conditionally ready to develop and test the numerical kernel
and the specified limited-domain boundary plan; **not ready for an unqualified
unchanged-global-domain historical experiment**. The supported-halo candidate gives
a concrete route without inventing missing currents, but does not remove the need
for boundary approval and validation.

**Obduction verdict:** defer implementation/experiments until the separate C policy
is approved. The strongest few-day rates are boundary-sensitive, broad damping
remains strong in interiors, and zero subsurface anomaly/empirical-gamma independence
are not validated. Numerical implicit stability would not resolve these questions.

The [analysis](../src/ssta_model/analysis/circulation_sensitivity.py) and
[thin runner](../experiments/audit_circulation_sensitivity.py) operate only on saved
fields and generate ignored output under
[runs/circulation_physical_sensitivity_audit/](archive/experiment_evidence/runs/circulation_physical_sensitivity_audit).
No production kernel or configuration was edited. Figures use the existing
matplotlib visualization extra; no dependencies were added. Run:

```sh
.venv/bin/python experiments/audit_circulation_sensitivity.py
.venv/bin/pytest -q
.venv/bin/ruff check .
```

Primary diagnostics are `audit.json`, `diagnostics.npz`,
[subduction maps](archive/experiment_evidence/runs/circulation_physical_sensitivity_audit/subduction_decomposition.png),
[boundary/extreme sensitivity](archive/experiment_evidence/runs/circulation_physical_sensitivity_audit/boundary_sensitivity_extremes.png),
[advection coverage/CFL](archive/experiment_evidence/runs/circulation_physical_sensitivity_audit/advection_coverage_CFL.png),
[combined mean velocity](archive/experiment_evidence/runs/circulation_physical_sensitivity_audit/mean_velocity_CFL.png)
and [damping/continuity maps](archive/experiment_evidence/runs/circulation_physical_sensitivity_audit/obduction_hotspots.png).
NPZ decomposition fields are m/s; CFL arrays are dimensionless and mask arrays
are 0/1. Colours may saturate; numerical extrema and original masks are preserved.
The source, candidate and manifest integrity checks pass before/after inspection.

[Eight focused tests](../tests/test_circulation_sensitivity.py) cover weighted CDFs,
non-finite support, spherical decomposition, a nonzero discrete product-rule
residual, CFL units/cos(latitude), periodic erosion/connectivity, regional cuts
versus missing currents/coastlines, and damping-area denominators. Final verification:
**120 Python tests passed; Ruff passed.** No historical simulation or temperature
advection/obduction update was executed.
