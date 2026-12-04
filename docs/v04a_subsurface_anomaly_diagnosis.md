# V04-A — Subsurface temperature anomalies and obduction diagnosis

**Observed base anomalies are appreciable on applied obduction support. Recommend
one subsequently authorized prescribed-subsurface sensitivity with a new,
contemporaneous zero-subsurface reference.** No ocean integration is performed
here. The result supports testing the zero-incoming-anomaly assumption; it does
not establish a self-contained ocean-memory closure or demonstrate correction of
the simulated variance deficit.

Close [V03-H](v03h_effective_surface_exchange.md) without replacing the existing
effective surface-exchange closure. Annual24, κ=1000 m²/s, the existing uniform
γ=16.072239642825945 W/(m² K), fixed geographically varying late-winter H and
the current numerical policy remain the working candidate. V02-R remains the
original accepted reference. Radiation rejection and earlier sensitivities are
unchanged. There is one prognostic fixed-layer anomaly, no prognostic SST,
additional layer, seasonal H, integration, parameter adjustment or Cesium product.

## Theory and actual exchange

The updated Czaja notes, 25 November2026, Eqs3,5–7,12,14–16, distinguish fixed-H
layer Θ′ from base Θ′b. Their source fingerprint and dimensional qualifications
remain in [notation](notation.md); inspected text remains under
[the notation evidence](../runs/notation_standardisation/notes.txt).
[V01-F](v01f_circulation_consistency.md),
[V01-G](v01g_expanded_cnes_transport.md) and
[V02-R](v02r_fixed_layer_baseline.md) document the applied coarse closure.

For outward horizontal divergence D in m³/s, the existing operator uses
`B_up=max(D,0)`, `B_down=max(-D,0)`, `S_u=-D/A` downward positive and
`lambda=B_up/(A H)` in s⁻¹. Positive outward divergence needs upward replacement.
Its generalized obduction tendency is `O=lambda*(Theta_b_prime-Theta_prime)`
in K/s. The current model sets **incoming anomaly**, not absolute temperature,
to zero, leaving `-lambda*Theta_prime`. Downward departures carry the local
anomaly: conservative heat transport includes `-B_down*Theta_prime`, but there
is no additional local subduction relaxation in gradient form. The independent
gradient/conservative forms agree in the existing paired-exchange tests.

Taking positive parts after coarse divergence aggregation loses cancelling
native gross exchange. This diagnosis neither replaces that operator nor
infers native gross inflows. Artificial horizontal reservoirs use separate
control temperatures on open horizontal faces; they are not Θ′b. The retained
support-interface qualification in [V03-E](v03e_transport_boundary_diagnosis.md)
does not identify a subsurface transport pathway.

## Sources, extraction and predeclared sensitivity

The [configuration](../configs/v04a_subsurface_anomaly_diagnosis.toml) and
preflight record the sampling definition and resource estimate before processing.
Reuse January2004–December2018,180 monthly mapped profiles, from the original
`data/raw/RG_ArgoClim_Temperature_2019.nc` and
`data/raw/RG_ArgoClim_Salinity_2019.nc`; each is2,216,207,772 bytes. Their SHA256s
remain respectively `89e75f8e891cfca338e55b39633a6213071ff6be910caba62983e31e4af34481`
and `6189df73dfe6a39b6bd523ba361ebde2fd97f718381204738dc6009f44f3eaf4`.
Source names are `ARGO_TEMPERATURE_MEAN/ANOMALY` and
`ARGO_SALINITY_MEAN/ANOMALY`. Raw coordinates match exactly:58 pressure levels
2.5–1975 dbar,145 latitudes−64.5…79.5°,360 longitudes20.5…379.5°.
Normalize/sort longitude, retaining original O01 footprint identifiers.
Depth is `-gsw.z_from_p(pressure,latitude)`, positive downward.

Reconstruct **absolute** historical static mean plus monthly anomaly, convert
Practical Salinity to Absolute Salinity with `gsw.SA_from_SP`, then convert
ITS-90 in-situ temperature with `gsw.pt0_from_t`, reference0 dbar, in float64.
This reuses [O01-T's qualified interpretation](o01t_argo_potential_temperature.md),
not an unconditional provider certification of these exact files or a conversion
to Conservative Temperature. The temperature metadata does not independently
certify in-situ/reference-pressure convention. Missing sentinels decode to NaN;
negative SP/invalid inputs/conversion failures cannot silently become zero.
Bathymetry/source mapping-mask meanings remain those audited in
[O01](o01_argo_fixed_layer_observations.md); the mapping-pressure mask is not
treated as a Boolean observation-quality guarantee. Actual finite required
T/SP samples determine vertical validity.

Primary extraction linearly interpolates between **adjacent recorded levels**
at each original native H before horizontal aggregation. No shallow/deep
extrapolation, gap bridging, H averaging before interpolation, clipping or
smoothing occurs. Native H spans10.2567–1221.1849 m in the original overlap
ledger; all539,990 contributions touching the retained common footprints have
valid geometrical brackets. Actual bracket gaps are9.8865–49.4619 m.

The predeclared sensitivity uses the **first recorded level strictly deeper
than H**, retaining valid primary brackets and a finite deeper sample. This is
based on the actual source spacing, not a selected physical depth offset.
Its sampled depth exceeds H by0.000121–49.3998 m. Only81,290 unique level/profile
pairs per month require conversion. All required inputs/conversions are valid.
No original Argo fixed-layer integrals or pressure EOFs are regenerated.

Subtract each local2004–2018 calendar-month climatology,15 samples per month.
With complete fixed support, subtraction commutes with the fixed linear spatial
operators; this equivalence is tested. No detrending, seasonal H, reference-period
switching or spatial recentering is used. Absolute base climatologies are retained
separately from K anomalies.

The flagged mapped estimate from O01-T remains: June2007,79.5°N,3.5°W,2.5 dbar,
T=−2.83099997°C, SP≈32.389, about1.05856 K below calculated freezing. It is not
clipped or removed. That shallow level is not required for this base extraction;
the inherited layer product and mapped-observation qualifications remain. Finite
mapped estimates, vertical/horizontal smoothing and common errors are not
equivalent to independent direct observations of water entering the layer.

## Matching the applied incoming support

The retained geometry supplies coarse net B_up, without an authoritative native
partition of that incoming flux. **An exact native incoming-flux aggregation
is therefore unavailable.** Use the predeclared local-base approximation:
for overlap piece j in coarse cell i,

`b_j = B_up_i * overlap_area_j / coarse_active_area_i`.

This allocates the existing **net** inflow uniformly per coarse physical active
area. It is an assumption, not measured native gross exchange. The actual
native H still determines the sampled base temperature and overlap volume.
For footprint k, `B_k=sum(b_j)`, `V_k=sum(A_j H_j)`,
`Theta_b_k=sum(b_j*Theta_b_j)/B_k`, and `lambda_k=B_k/V_k`.
Thus `rho*cp*B_k*Theta_b_k` is incoming anomalous heat rate in W and
`86400*lambda_k*Theta_b_k` is K/day. Independent contribution sums, sparse
reductions and saved product identities agree. Constants remain rho1025 kg/m³
and cp3990 J/(kg K).

Base-area means use A_j; incoming means use b_j; tendencies use V_k. These are
distinct weights. The footprint-effective lambda is a diagnostic remapping,
not a replacement model operator. The sink uses the original O01-T physical-volume
layer anomaly, assumed uniform within each footprint. Consequently its products
are observational footprint approximations, not exact native/coarse-cell
exchange evaluations on a resolved three-dimensional observed flow.

All22,052 original O02 footprints retain complete base support for180 months:
191.618811 million km² and2.5633684e16 m³,83.9671% of model active area and
88.8881% of active volume. Of these,19,177 contain positive allocated applied
incoming transport;2,875 have no applied incoming flux, rather than missing
observations. Incoming-weighted temperature is undefined where B=0. Missing
observations would remain missing; neither missing profiles nor unsupported
transport are interpreted as observed zero anomaly.

Positive-incoming diagnostic footprints cover167.386549 million km² including
79.838864 million km² of actual applied-obduction overlap. The latter is84.9740%
of the model's93.956766 million km² obduction area. Retained incoming transport
is**805.352963 Sv of926.437715 Sv,86.9301%**. The uncovered121.084751 Sv is not
zero-filled. The original O02 primary mask is unchanged.

| Diagnostic group | Footprints | Covered incoming Sv | Obduction-overlap area, million km² |
|---|---:|---:|---:|
| North | 6,097 | 270.784819 | 24.766908 |
| South | 13,080 | 534.568144 | 55.071956 |
| North Atlantic | 2,240 | 157.569131 | 9.122304 |
| North Pacific | 3,288 | 76.437972 | 13.959218 |
| South Atlantic | 2,676 | 114.326302 | 12.081159 |
| Southern Indian Ocean | 3,829 | 194.143334 | 16.116679 |
| H<50 m | 428 | 9.461351 | 1.890911 |
| H50–150 m | 12,721 | 337.753011 | 54.245284 |
| H≥150 m | 6,028 | 458.138601 | 23.702669 |
| Fully supported ≥100 km interior | 16,725 | 680.413166 | 70.210051 |
| Support-interface-adjacent footprints | 1,396 | 63.686699 | 5.067395 |

Regional/H area, volume, incoming transport and model denominators remain in
[coverage_verified.json](../runs/scientific_analysis/v04a_subsurface_anomaly_diagnosis/coverage_verified.json).
Bins use original footprint H_effective; model inventories use original coarse H.
Whole diagnostic footprint area is distinct from its positive-incoming overlap.
The original V03-E interior classification is reused, without changing support.
The initial inventory mistakenly used zero cell-centre distance to identify
model boundary cells. Actual distances to faces are positive. A narrow metadata
correction uses the original saved `boundary_adjacent` mask:6,872 model cells,
10.677090 million km² and59.265760 Sv incoming. Whole support-interface-touching
observational footprints include additional interior pieces, so their transport
is not a subset of that coarse boundary-only inventory. The original
`coverage.json` is retained; `coverage_inventory_correction.json` lists all eight
changed model-denominator entries. No temperatures, footprint classification,
statistics or other inventory values changed; extraction was not repeated.

## Variability and relationships

Reuse [O02](o02_statistical_evaluation.md) population1/N local variance, physical
overlap-area statistical weights, pairwise Pearson ACF, area-weighted EOFs and
its saved spatial pairs. No cellwise standardization or observation interpolation.
Local correlation averages are distinct from correlations of regional means.
The legacy label Global means combined common **extratropics**.

| Group | Base local variance K² | Layer local variance K² | Mean local base/layer r | Base monthly lag1 |
|---|---:|---:|---:|---:|
| Combined | 0.261886 | 0.210372 | 0.7969 | 0.5796 |
| North | 0.376393 | 0.308150 | 0.8362 | 0.6474 |
| South | 0.205888 | 0.162555 | 0.7777 | 0.5464 |
| North Atlantic | 0.376098 | 0.317922 | 0.8412 | 0.6360 |
| North Pacific | 0.397851 | 0.323553 | 0.8329 | 0.6674 |
| South Atlantic | 0.315579 | 0.227277 | 0.7730 | 0.4972 |
| Southern Indian Ocean | 0.246794 | 0.196124 | 0.8297 | 0.4913 |
| H<50 m | 0.326538 | 0.249956 | 0.8852 | 0.6015 |
| H50–150 m | 0.277001 | 0.216723 | 0.7765 | 0.5908 |
| H≥150 m | 0.217034 | 0.190311 | 0.8403 | 0.5488 |
| Fully supported interior | 0.270570 | 0.218855 | 0.7962 | 0.5764 |

Combined base RMS is0.51175 K. Its area-mean regional series variance is0.0037074
K² and lag1 is0.9217, versus local lag1=0.5796. Regional base/layer r is0.9328,
distinct from mean local r=0.7969. The leading combined EOF eigenvalues are
0.024446,0.011029,0.009726 K², explaining9.3346%,4.2114%,3.7137% of local
area-weighted variance. Basin leading fractions are19.886% North Atlantic,
18.316% North Pacific,11.602% South Atlantic and7.664% Southern Indian.

Using identical symmetric O02 pairs at200–400 km, base/layer/annual24 combined
forcing correlations are0.561/0.652/0.894 North Atlantic,0.557/0.651/0.922 North
Pacific,0.415/0.543/0.902 South Atlantic and0.408/0.501/0.917 Southern Indian.
Subsurface variability is less spatially concentrated/coherent than the
low-dimensional atmospheric reconstruction on these matched samples.

Nonoverlapping seasonal means have59 complete DJF/MAM/JJA/SON samples; annual
means have15. Successive local winters have14 northern DJF and15 southern JJA
means. No incomplete windows are padded. Northern/southern base variances K²
are0.24936/0.12406 seasonal,0.15096/0.05309 annual and0.20598/0.11381 winter.
Corresponding local lag1 values are0.5840/0.4309 between seasons,
0.3289/0.2155 between years and0.2343/0.0572 between winters. Coarse-scale
regional persistence differs: annual regional lag1=0.6390/0.8731. These limited
samples do not establish decadal or interdecadal memory.

Positive lag in the relationship tables means base at t versus layer at t+lag.
Mean local r is0.4660 at+1 month,0.2603 at+3,0.1647 at+6 and0.0394 at+12;
at−1/−3/−6/−12 it is0.5322/0.3496/0.2531/0.0900. Contemporaneous vertical
correlation, lag asymmetry and common mapped errors do not resolve a
subduction-to-obduction pathway or establish causal ocean memory.

The immediately-below-H sensitivity retains all19,177 footprints. Its local
variance is0.263154 K² versus0.261886 primary, RMS anomaly difference0.05063 K
and mean local r0.99305. In deep H the corresponding values are0.216732 versus
0.217034 K²,0.03014 K and0.99626. Conclusions are not driven by choosing the
exact interpolation endpoint. Interior base variance0.27057 K² and persistence
0.5764 likewise retain the primary finding away from artificial opens.

## Missing incoming tendency and diagnostic exchange

Evaluate on observed fields, not model trajectories:
`f_b=86400*lambda*Theta_b_prime`,
`O_zero=-86400*lambda*Theta_observed_prime`, and
`O_nonzero=f_b+O_zero`, all K/day. Compare the original annual24 turbulent and
Ekman maps with their unmodified2004–2018 historical PCs, no refit or new forcing
cube. Retain the original1979–2026 forcing reference rather than silently
recentering those runtime sources to the Argo period. Their area means therefore
need not be zero. The observation operator is the original physical-volume
operator; all retained footprints have zero weight on the shared polar cap.
No polar constraint is removed.

| Group | Incoming RMS | Zero-source exchange RMS | Nonzero-source exchange RMS | Turbulent+Ekman RMS |
|---|---:|---:|---:|---:|
| Combined | 0.005500 | 0.004874 | 0.001966 | 0.004263 |
| North | 0.006759 | 0.006052 | 0.002449 | 0.005582 |
| South | 0.004764 | 0.004178 | 0.001679 | 0.003439 |
| North Atlantic | 0.009482 | 0.008675 | 0.003319 | 0.005994 |
| North Pacific | 0.004516 | 0.003824 | 0.001700 | 0.005445 |
| South Atlantic | 0.006741 | 0.005676 | 0.002309 | 0.003451 |
| Southern Indian Ocean | 0.005868 | 0.005285 | 0.001981 | 0.003683 |
| H<50 m | 0.007901 | 0.006783 | 0.002864 | 0.008952 |
| H50–150 m | 0.005589 | 0.004868 | 0.002017 | 0.004465 |
| H≥150 m | 0.004958 | 0.004660 | 0.001708 | 0.002763 |
| Fully supported interior | 0.005515 | 0.004896 | 0.001915 | 0.004078 |

All table units are K/day. Combined local tendency variances K²/day² are
3.02447e−5 incoming,2.37523e−5 zero-source exchange,3.86482e−6 generalized
exchange,1.11822e−5 turbulent,4.98028e−6 Ekman and1.80933e−5 atmospheric sum.
The incoming/relaxation covariance is**−2.50661e−5 K²/day²**: variance of their
sum includes twice this signed covariance. Generalized exchange variance is
83.73% smaller than the zero-source sampled sink,86.56% smaller in deep H;
these are observed-field diagnostic cancellations, not predicted simulated gains.

Incoming covariance with turbulent and Ekman tendencies is+1.21275e−7 and
+1.25871e−7 K²/day²; turbulent/Ekman covariance is+9.65423e−7. Incoming covariance
with their sum is+2.47146e−7, with regional deterioration/sign changes retained:
South Atlantic has−1.23851e−7. Independence is not assumed. Signed means of
the three observational exchange terms are at roundoff zero by climatology;
turbulent/Ekman/combined means are−4.93929e−5/+3.10983e−5/−1.82946e−5 K/day.

Sampled products Θ′O, in K²/day, give−0.00105835 for the present sink,
+0.00109341 for incoming anomalies and+0.00003507 for generalized exchange.
The latter contains+0.00016769 positive and−0.00013262 negative contributions.
Incoming reinforces warm/cold observed anomalies in39.79%/41.67% of area-month
weight; generalized exchange in21.63%/21.17%. The current sink always weakens
either sign. Deep generalized net product is only+1.21590e−6 K²/day compared
with−0.00103779 from the present sink. Net signs are sampled conditional
relationships; they do not prove energy generation or a causal memory mechanism.

These are **not actual integrated process increments**, monthly midpoint
allocations or a decomposition of time-averaged variance. Do not equate them
with [V03-C's actual finite-interval quadratic budgets](v03c_temperature_variability_budget.md).
Within-month transport/temperature covariance cannot be recovered from these
monthly mapped observations, and no such history is reconstructed.

## Interpretation and one recommendation

Demonstrated: observed base variability is substantial, including deep H;
its omitted source is comparable to atmospheric heating and strongly cancels
the diagnostic zero-source relaxation on the same observed fields. It persists
longer locally than annual24 combined forcing (lag1=0.5796 versus0.0694), but
less than the observed layer (0.6400). Deep incoming RMS is1.79 times atmospheric
RMS. The same relationships persist in fully supported interiors.

Plausible but unresolved: zero incoming anomalies may excessively weaken
deep-layer variability. Actual model states, exchange covariance, circulation,
boundary responses and excessive simulated persistence would change together
under a new source. Adding persistent external anomalies need not improve
decorrelation or Argo agreement. A15-year mapped product, unknown native inflow
partition, coarse net geometry and correlated observational errors do not
establish internally generated long-timescale memory.

**Recommend one controlled prescribed-subsurface-anomaly sensitivity over a
supported2004–2018 observational interval, with contemporaneous historical
annual24 atmosphere and a fresh matched zero-subsurface reference over exactly
the same dates and initialization.** A direct response comparison against
noncoeval1979–1984 V03-B2 would be invalid. A future authorization must specify
the common interval, source mapping and missing-support treatment; this diagnosis
does not provide an automatically accepted prognostic boundary condition.
Do not implement that experiment here. Prescribed Argo anomalies remain external
information, not a self-contained stochastic closure or a delayed transport model.

## Products, resource use and verification

Products are under [the V04-A directory](../runs/scientific_analysis/v04a_subsurface_anomaly_diagnosis/).
The compressed float64 [subsurface product](../runs/scientific_analysis/v04a_subsurface_anomaly_diagnosis/subsurface_anomalies.nc)
retains area/incoming primary anomalies, below-base anomalies, separate12-month
climatologies, support flags, coordinates, A/V/B/lambda, depth, diagnostic variance
maps and base/layer correlations. It references the unchanged layer product.
Compact JSON retains coverage, regional series, EOFs, all12 ACF lags, cross-lag
relationships, timescales, original pair statistics, signed covariances,
quadratic diagnostics and sensitivity results. Generic reused statistical keys
ending `_K`/`_K2` carry the attached field units: for tendency fields read them
as K/day and K²/day², not temperatures. Explicit covariance/product keys have
their dimensional units in their names.

Three figure families, PNG/PDF: coverage/amplitude; persistence/layer relationship;
missing tendency/depth dependence. No duplicate raw records, geometry,
atmospheric coefficients, existing trajectories or full forcing cubes. The
[M01 retention guidance](m01_storage_cleanup_completion.md) remains unchanged.

Preflight estimated180–600 s processing,1.5 GB peak memory and<180 MB output.
Actual extraction/statistics took**100.815 s**, peak RSS**1,047,887,872 bytes**;
the analysis-stage output was88,157,401 bytes. Including figures, report, logs
and seals, final output is approximately93 MB, below the180 MB limit; final
exact size is returned by read-only verification.

- **513 Python tests pass**, including ten new focused tests; the existing
  thermodynamic and paired-exchange tests also pass in the focused check.
- Ruff lint and formatting checks pass for319 source/test/experiment files.
- Tests cover adjacent/exact brackets, missing intervals, no extrapolation,
  native-H-before-aggregation,15-sample climatologies, fixed-weight climate
  commutation, conservative incoming weighting, zero-anomaly recovery, exchange
  signs and heat-rate/tendency units.
- Independent saved-product reconstruction verifies180 dates, finite/missing
  support, B=lambda*V and all three saved tendency variance fields. Maximum
  calendar-anomaly mean residual is1.12e−14 K.
- Initial existing V03-H read-only verification passes through all inherited
  seals, external inputs and protected scientific products. The final V04-A
  verifier checks21,830 inherited records, new seals, saved-product identities,
  both source archives, sibling Git/ignore state and the existing verification
  chain. Original execution evidence and historical hashes are never rewritten.

Execution and publication source snapshots are separate. The publication phase
adds an independent read-only saved-product verifier and corrects only the
boundary inventory described above; original processing sources remain archived
unchanged. The reused vertical-observation utility was absent from the inherited
flat fingerprint list: its additional fingerprint is checked against the unchanged
starting-commit blob and included in the new seal, without amending historical
manifests. Acceptance, source fingerprints, software evidence,
integrity manifest and final verification log accompany the outputs. Globetest
is read-only. Source, tests, configuration and this report alone are published;
generated scientific products remain ignored.
