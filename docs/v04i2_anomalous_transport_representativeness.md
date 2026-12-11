# V04-I2 — anomalous transport operator and gradient representativeness

**Completed offline11December2026. No integration, acquisition, circulation/source replacement, attenuation, physical tuning, Git publication or V05.**

## Decision and exactly one next action

**Defer anomalous-geostrophic source promotion and historical integration.** The unusually large heating is independently reproduced and persists with directly evaluated supported gradients and established native MUSCL. Numerical reconstruction and footprint geometry/exchange cause material local disagreements, but do not collapse the overall excessive scale. The benchmark does not validate the prescribed observed-state interaction as an external source or fix V04-I’s worsened observed residual.

**Exactly one next action: defer the anomalous-transport integration branch pending independent depth-resolved transport/background-gradient and vertical-exchange constraints.** Retain the current CNES/E3 mean circulation, annual24 and fixed-H reference. Do not start another tuning/attenuation exercise, global acquisition, subsequent benchmark or integration automatically. This is a bounded negative/qualified result, not a claim anomalous ocean transport is physically unimportant.

## Context, authoritative evidence and physical convention

Repository guidance, maintained state/cumulative provenance, updated Czaja notes/canonical notation, V01-F and G/G2/H/H2/I provide context. Unpublished G2/H/H2/I completion receipts/seals and exact document predecessors verified. Use canonical I `statistics_with_explicit_units.json` and `physical_exchange_support.nc`; never use superseded units or noncore partial-divergence buffers as physical data. These original products, configurations and failed-sign evidence remain unchanged. Exact I2 starting state/parent inventory and maintained-document predecessors are retained. The valid sealed legacy chain is reused rather than rerunning whole legacy preservation unnecessarily.

The explicit positive-upward-inflow convention is unchanged:

```text
D=sum(F_out); B_up=max(D,0); B_down=max(-D,0)
V*dTdt=-sum(F_out*T_face)+B_up*T_base-B_down*T_cell
      =-sum(F_out*(T_face-T_cell))+B_up*(T_base-T_cell)
```

All exchange uses **total reference-plus-anomalous** flow. It is not max(D_prime,0). Constant-temperature, common-reference, internal-face and restricted-boundary identities are checked; original physical/numerical settings are preserved. No new prognostic layer, salt state, seasonal H or forcing generator.

## 1. Independent physical scale reproduction

Re-read the retained absolute monthly DUACS source, rather than merely copying I tendencies. Strictly interpolate to original0.25° contributing locations, apply original A_jH_j/ΣA_jH_j weights through a separate sparse aggregation, compute local15-sample calendar climatologies for all180months, and independently compare the surface anomalies with H2. Add the retained relative-layer shear only for reproducing I’s **conditional layer** vector product. Benchmark operators below all use **surface-only** anomalies consistently.

Background is the authoritative O01-T absolute fixed-layer potential-temperature mean. Independent east/north finite differences use spherical distances Rcos(phi)Δlambda and RΔphi in metres, R=6371000m; grad in K/m, velocity east/north m/s, sign−u′gradTheta, conversion86400s/day. No Coriolis inversion is performed: DUACS supplied east/north conventions are retained. Native-H weighting, chronological calendar alignment and original areas are explicitly preserved.

Strict reproduction of I on404cells/all180months has maximum error**1.35e-15K/day**. An initially stricter high-precision comparison exposed the original coordinate-array float32 trigonometric metric arithmetic: retaining float64 distances changes individual products by at most**6.65e-08K/day**. Both versions are saved. Matching the original metric precision restores strict reproduction without loosening tolerance or changing I. This negligible numerical sensitivity cannot explain the large heating.

Untrimmed empirical distributions (unweighted point/month quantiles; physical-area weights used for comparisons/correlations):

| Quantity | min | p10 | median | p90 | p99 | max |
|---|---:|---:|---:|---:|---:|---:|
| Velocity magnitude m/s | 0.00042901 | 0.0435786 | 0.144506 | 0.362239 | 0.64007 | 1.28436 |
| Background B gradient K/100km | 0.0496843 | 0.219843 | 0.527839 | 2.53643 | 4.12144 | 4.37712 |
| Actual current/gradient cosine | -1 | -0.942555 | 0.0102132 | 0.945476 | 0.999438 | 1 |

No inconvenient extreme, source amplitude or direction is clipped in calculations. Actual signed zonal/meridional products are retained, not speed×gradient magnitude alone. On404cells with actual month-day/area weights, zonal/meridional/total RMS0.090483/0.160891/0.174477K/day. Signed means−1.2355e−6/+2.0695e−7/−1.0286e−6K/day; signed zonal–meridional covariance−0.00181534(K/day)² exactly reassembles the total variance. Regional-mean variance is distinct from local-variance averages.

Across local cells, heating variance has original-area-weighted correlation0.74088 with gradient magnitude,0.40560 with current RMS, and−0.07828 with mean squared alignment. Concentration is more strongly associated with sharp background gradients than with current magnitude in these comparisons. These factors are correlated and heating is their product: this is **not a unique causal or independent variance decomposition**. Broad positive/negative alignments are retained; a near-zero median cosine does not imply small instantaneous heating.

## 2. Four background-gradient representations

- **A:** original model annual background SST-gradient proxy; retain original surface/epoch qualifications, not a newly coeval layer field.
- **B:** gradient of geographically varying fixed-layer mean potential temperature, as in I.
- **C:** direct vertical average of horizontal mean potential-temperature gradients on common pressure surfaces, then integrate to each original native H before aggregation.
- **D:** I’s approximate variable-H correction, gradTheta−(Tbase−Theta)gradH/H. It is not assumed exact for a mixed-H footprint.

Direct C is bounded to16 examples (8intermediate,8deep), selected **before C evaluation** as median and strongest B-gradient representative per H/current-speed stratum. Example selection uses unweighted speed quartiles; benchmark population quartiles below use original area. The77 distinct target/cardinal-halo profiles are a small regional subset, not global hydrographic reprocessing. Retain up to49 source pressure levels2.5–1250dbar where supported; only original positive native-H weights enter the integral.

Reconstruct monthly absolute original RG T/SP, then qualified GSW3.6.19 SA and potential temperature referenced0dbar **before** temporal averaging. Preserve the original conditional ITS90/PSS78 interpretation, both pressure-dependent mapping masks, BATHYMETRY_MASK==1 policy, finite SP≥0 and contiguous supported prefixes. No gap bridging, lower extrapolation, invented intermediate states or temperature clipping. Upper cap is the original constant shallowest profile from0to2.5dbar depth. Pressure dbar is not geometric depth; original pressure-to-depth/native-H quadrature is retained.

Horizontal gradients are taken on common surfaces **before** variable-H integration. A pressure surface is only an approximation to a common geometric-depth surface; latitude/depth-coordinate differences remain a qualification. Multiplying integrated C by a surface-uniform anomaly is conditional, not the exact depth-resolved velocity×temperature-gradient product. Full monthly3D shear was not retained by H/H2 and is not invented here.

| Gradient | Vector RMS K/m, selected16 | Surface-uniform heating RMS K/day | RMS heating difference from C | Mean angle from C ° |
|---|---:|---:|---:|---:|
| A | 1.9640741e-05 | 0.200891 | 0.082975 | 18.934 |
| B | 2.0756658e-05 | 0.223768 | 0.051377 | 10.565 |
| C | 2.3762196e-05 | 0.261397 | 0.000000 | 0.000 |
| D | 2.3928856e-05 | 0.262901 | 0.005585 | 1.249 |

These are matched **selected-example** physical-area comparisons, not regional area estimates. C is larger, not smaller, than B here. Intermediate C/B heating RMS0.28864/0.24827; deep0.23191/0.19709K/day. D closely approximates C in these examples (overall difference0.005585K/day; deep D/C0.231946/0.231909). Signed east/north differences, angles and a separate9-example intersection with native-operator support are saved; on that9-example intersection B/C heating0.22105/0.26194K/day. A/B/C/D all use the same surface anomalies and support within each contrast.

A controlled horizontally uniform but vertically stratified field on common geometric-depth levels gives **zero direct horizontal gradient and advection**, even with variable H; its layer means differ. The exact production common-level derivative and original vertical quadrature are exercised. Stored C is independently reproduced bitwise from the retained converted profile means without rerunning hydrography.

This verifies noncommutation of a variable-H layer average and horizontal differentiation. It does **not** make D a replacement for mass-balanced vertical exchange. Gradient comparisons are standalone; no horizontal correction is added twice to the paired benchmark or used to remove exchange. A’s surface/epoch differences and C’s pressure approximation prevent treating all A−C differences as pure vertical bias.

## 3. Native versus footprint snapshot design

**Native terminology:** the actual E3 solver grid is0.5°, including its original polar geometry. Original source currents/H are0.25°, observation footprints1°, DUACS nominal0.125°. No nonexistent0.25° model temperature trajectory is invented. N1 evaluates the original **solver-native** E3 geometry and established MaskedMUSCL MC reconstruction; N2 uses the identical geometry/faces with first-order donor traces; P1 uses existing I footprint shared-face donor geometry.

Prepare H_j*u_surface_prime on original0.25° native contributors, strictly sampled from monthly DUACS. Original native boundary-face transports are conservatively summed with the established outer-face routine to E3 faces. Original supported mean E3 east/south transports, including original mean Ekman, are unchanged in reference/perturbed contrasts. Add **only** anomalous geostrophic transport: no duplicated anomalous Ekman heating, new mean anchor or H/shear correction in this surface-only operator benchmark.

Outside the supplied rectangle, unknown ocean anomalies remain NaN, never zero; authoritative original land faces alone retain known impermeable zero. Complete known faces over all60months are required. The regional kernel has2,233 supported E3 core cells, with known tracer halos; original independent-interior/dependency screening is applied. An independent **two-full-cardinal-ring** check confirms every contribution to all284accepted footprints is safe under any changed donor direction, not just mean flow. Unknown open inflow temperatures are never substituted. Diagnostic restrictions do not alter any production mask or boundary.

Original O02 physical-volume observation weights project native tendencies **before** comparison.326footprints meet the preliminary native mean-reference interior screen; the full common N1/N2/P1, tracer and all-date intersection is284cells,70.6351% original H2 area. Intermediate167cells,62.9244% original group area; deep117cells,86.1530%. No shallow population inference. Complete contributor support is required, not partial-weight renormalization. All284also pass the all-donor halo check; no support was selected by heating magnitude.

A physically referenced known synthetic native background is built by the original normalized overlap-volume-transpose lift P (not an exact inverse) of the qualified O01-T mean layer field. P1 receives its original O02 projection, not a different field chosen for a favourable result. This **is not native observational truth or the model’s original SST field**; it makes the tracer information in the controlled comparison explicit. Physical V04-A base means are lifted/projected in the same way. Unknown base values exclude comparisons. B0/D0 both used known zero incoming anomaly, so benchmark base anomaly is0while absolute base temperature remains its nonzero physical background.

Evaluate background alone, background+B0 endpoint anomalies, and background+D0 endpoint anomalies, separately. Model state files are read by reference; no trajectory is rerun or copied to output. Exactly60monthly labelsFebruary2008–January2013; each stored endpoint is at the following month boundary (March2008–February2013), not an Argo monthly mean. Pairing these endpoint snapshots with contemporaneous DUACS monthly means is explicitly approximate, not an actual integrated transport budget. Actual endpoint times and velocity month labels are retained. Calendar-day statistical weights are used identically within contrasts; they do not turn snapshot tendencies into process integrals.

N1/N2 are compared with the same physical background/base/model states. P1 receives their physical-volume projection, intentionally losing subfootprint tracer information. The additional control re-lifts projected model anomalies to the **same native MUSCL** geometry, keeping background/base fixed, to quantify anomaly-information loss separately. It is not another circulation choice.

**Exact conservative native-to-footprint face summation is unavailable:** E3 centres0.125+0.5n imply faces0.375+0.5n, whereas Argo rectangles have integer-degree edges. They do not coincide; neither original source faces provide exact cut-face fluxes. No cut-cell geometry, unknown tracer or within-cell flow was invented to force compatibility. Only0.25→0.5° outer-face summation is exact. Consequently N2−P1 includes geometry/face aggregation, centre interpolation, projected tracer and exchange effects and is not uniquely attributable to one of them.

## 4. Controlled quantitative results

All values below are paired **reference-versus-perturbed differences**, including positive upward inflow and local downward departure, in K/day. They retain raw signed means; unlike I’s final forcing-anomaly products, snapshot differences are not separately calendar-centred. This distinction, populations and time operators prohibit casually comparing an overall I interval RMS with a benchmark snapshot RMS.

| Condition | N1 MUSCL RMS | N2 native donor RMS | P1 footprint donor RMS | RMS N1−N2 | RMS N2−P1 | RMS N1−P1 |
|---|---:|---:|---:|---:|---:|---:|
| Background (identical B0/D0) | 0.164276 | 0.170350 | 0.169358 | 0.032296 | 0.075481 | 0.082749 |
| Background+B0 | 0.163116 | 0.168454 | 0.167057 | 0.031451 | 0.074185 | 0.081410 |
| Background+D0 | 0.168522 | 0.173074 | 0.170346 | 0.033347 | 0.074779 | 0.083305 |

Background signed means N1/N2/P1=−0.015833/−0.018120/−0.030155K/day. First-order reconstruction changes local fields materially (0.03230K/day background difference), but reduces/increases overall source RMS only modestly: native MUSCL0.16428 versus donor0.17035. It does not explain away the excessive scale. N2−P1 geometry/mapping/paired difference0.07548 and N1−P1 total0.08275 are large local disagreements even though aggregate RMS magnitudes are similar. No operator was chosen because of an Argo residual.

| Case/regime | Cells | N1 RMS | N2 RMS | P1 RMS | RMS reconstruction difference | RMS mixed geometry/mapping difference |
|---|---:|---:|---:|---:|---:|---:|
| B0/H_50_150 | 167 | 0.197141 | 0.203273 | 0.200563 | 0.038317 | 0.087082 |
| B0/H_ge150 | 117 | 0.095600 | 0.099661 | 0.101763 | 0.017506 | 0.050397 |
| B0/Gulf_Stream | 85 | 0.181072 | 0.188077 | 0.185525 | 0.034858 | 0.083391 |
| B0/Extension | 135 | 0.177462 | 0.181664 | 0.176901 | 0.033525 | 0.073850 |
| D0/H_50_150 | 167 | 0.203893 | 0.208958 | 0.204513 | 0.040774 | 0.087710 |
| D0/H_ge150 | 117 | 0.098123 | 0.102078 | 0.103760 | 0.018096 | 0.050968 |
| D0/Gulf_Stream | 85 | 0.190414 | 0.196413 | 0.191506 | 0.037732 | 0.084132 |
| D0/Extension | 135 | 0.181226 | 0.184748 | 0.179465 | 0.034891 | 0.074836 |

Original CNES-speed physical-area quartiles, median B-gradient regimes and geographical front boxes retain full signed/component/RMS/local/regional statistics. Gulf Stream30–40N/80–60W and extension35–45N/60–40W overlap; do not sum them. Difference maps concentrate in fronts/extension and some deep-H margins, not only weak-current or shallow cells. Depth/regime differences do not justify source attenuation or clipping.

### State interaction and tracer information

Actual background-to-background+saved-state interaction RMS N1/N2/P1: B0 **0.01672/0.01579/0.02017**, D0 **0.02523/0.02342/0.02628K/day**. MC limiter and exchange/donor changes are evaluated on each total field; these are actual differences, not asserted linear superposition of independently traced temperatures. Background values are identical across B0/D0, verified exactly.

Model-anomaly projection/re-lift causes footprint round-trip RMS0.009587K B0 and0.016309K D0. Corresponding native MUSCL tendency-difference RMS is0.007918/0.012717K/day. Background layer/base round-trip differences relative to original I fields are0.084615/0.093128K, so the benchmark background is explicitly distinguished from raw observational footprints. Round-trip temperature loss is not a complete native information-error bound. G2’s smoother model states cannot bound errors in much sharper observed anomalies or gradients.

### Paired exchange and direction switches

Conservative horizontal flux, D*T_cell correction, positive upward relaxation and their interactions are retained separately. Large horizontal/divergence terms cancel; they are not independent source variances. On the background, projected native vertical-difference RMS0.033240 versus P1 0.063203K/day; N2−P1 vertical difference0.054599K/day. It materially contributes to operator disagreement, without uniquely separating all geometric causes.

On identical284cell/month-day support, RMS upward-rate anomalies are **2.529209e-07s⁻¹ native**, **4.703146e-07s⁻¹ P1**. Native mean rate anomaly1.024837e-07 versus P11.90837e-07s⁻¹. Taking positive parts, projecting and changing face geometry do not commute.

The physical-volume-weighted fraction of contributing native cells switching divergence sign is36.960%; the footprint event fraction is42.927%. These are **different event definitions**, not a direct classification accuracy. Both use total reference-plus-anomaly divergence; no max(D_prime,0). Transport-only re-evaluation independently reproduces the stored native/P1 background vertical tendencies without loading or advancing trajectories.

### Exact contrast algebra and signed covariance

N1−P1=(N1−N2)+(N2−P1) holds exactly on matched support. For B0 background+state, reconstruction variance0.00073833, mixed geometry/mapping variance0.00514287, signed covariance+0.000064782 yield combined0.00601076(K/day)². Maximum grouped two-way variance reassembly error5.20e−18. No independence is assumed.

The three-way matrix additionally includes N1_lifted−N1true. Its sum targets **N1_lifted−P1**, not the previous N1true−P1. B0 covariances of tracer-loss difference with reconstruction/mixed difference are−1.08479e−5/−3.72465e−5; D0−7.56294e−5/−0.000117364(K/day)². These signed terms prevent assigning independent error fractions. Three-way reassembly errors1.73e−18. This exact contrast algebra does not establish uniquely independent physical observational errors.

## 5. Relation to original I and observed residual

On explicitly intersected284cells and60source calendar labels, original I conditional-layer/surface-only/observed-state monthly RMS are0.173264/0.173790/0.205157K/day; original G B midpoint residual scale0.092453K/day. Those are contextual scales: the G intervals are actual midpoint gaps while benchmark temperatures are endpoints, and original I uses observed rather than simulated state interaction and its own calendar centring. The G context uses its actual midpoint-gap durations, not snapshot-month statistical weights; the earlier calendar-label-weighted context is preserved with explicit accounting. No native array is compared directly to footprints without the original volume operator.

N1−P1 disagreement0.08141/0.08330K/day for B0/D0 is comparable to that residual scale. But it is a controlled synthetic known-state operator discrepancy, **not measured observational error**. It is not subtracted from the observed residual, and no new augmented observational residual is optimized. Original I’s internally matched residual worsening remains unchanged. Similar overall native/footprint RMS does not validate local phase or exchange, nor does the largest disagreement justify choosing a favourable operator.

## 6. Readiness decision and limitations

Demonstrated: large tendencies reproduce independently; directly integrated supported gradients do not remove them; MUSCL versus donor is a material local effect but not an overall scale collapse; geometry/mapping/paired exchange contributes larger differences; information loss and signed covariance are nonzero. The physical sign/conservation convention is correct. The excessive magnitude therefore is not just a seconds/day, east/north sign, native-H weighting or coordinate-roundoff mistake.

Not demonstrated: exact3D anomalous geostrophic heat transport, observed absolute layer-velocity truth, validated vertical exchange, observational error bounds or readiness for coupled historical integration. Native background/base are qualified lifted fields, DUACS/Argo resolutions and references differ, pressure gradients approximate common-depth gradients, source/state snapshots omit unresolved submonthly covariance, and modeled states are smoother. Surface-uniform transport is not justified through H merely because a mean-shear correction was modest. The I observed-state interaction must not be prescribed as independent external forcing.

**No candidate is approved for subsequent integration.** A future revisit would need matched depth-resolved velocity/reference, supported background gradients/covariance and vertical-exchange information, with a fully face-consistent coupled operator. T/SP alone cannot provide independent absolute velocity. Existing profiles could support further conditional regional reconstruction, but that is not independent validation or authorization for another open-ended diagnostic sequence. Do not infer uncertainty is solved by choosing the smallest RMS, a velocity scale factor, a fitted gradient or clipped extreme.

**Exactly one next action is deferral of this integration/source branch pending those physical constraints.** Preserve the present reference and the diagnosed negative evidence for the dissertation. No additional acquisition, new simulation, source implementation, seasonal H, circulation replacement, fitted forcing, stochastic generation or V05 is started.

## 7. Numerical, software and preservation verification

Six focused tests exercise the production common-level derivative with uniform horizontal/stratified vertical temperature and variable H; native donor/MUSCL constant net tendency under arbitrary divergence; common-temperature-reference invariance; shared-face/restricted-domain mass/heat identities; and unknown-tracer masking. Existing I tests retain exchange-direction switching and signed covariance reassembly. Full software suite595tests passes, with the original Starlette/httpx warning; Ruff365files.

Initial strict reproduction exposed float-metric precision, not an amplitude correction; original and double-metric results retained. Initial source-normalization and pressure-mask shape errors stopped before accepted hydrographic conversion; fixed using the established paired-source/pressure-dependent support convention. A failed NetCDF integer-time encoding attempt is preserved; canonical outputs retain actual monthly datetimes. The initial test mistakenly demanded that individually cancelling flux/divergence components each vanish under uniform temperature; corrected to the specified **net** constant-temperature criterion, explicit component cancellation and unchanged vertical relaxation, with unchanged tolerances. Physics/results were not changed to pass it.

Additional native restricted-volume/heat ledgers were verified at every evaluation; rerun comparison proved all prior benchmark values unchanged. Final two-ring halo proof covers all284accepted cells under any donor change. Original first passes and failed execution records remain; none are silently overwritten or used as canonical results. Exact final source/document/config versions, input/state fingerprints, control identities, tests and final preservation are retained.

Pre-execution estimate300–1200s,2GB peak,200MB compact outputs,2figure families. No timer/peak-memory measurement is invented; exact retained storage is in the completion receipt. Bounded77-profile monthly conversion is not full global hydrography. No original trajectory or daily DUACS archive is duplicated. Final preservation checks G2/H/H2/I seals/receipts, immutable parent inventory, all scientific/state inputs, own evidence and exact maintained-document predecessors; globetest remains read-only. Only exact documented research-document versions can account for live hash changes, never scientific mismatches. No commit/push.

- [Configuration](../configs/v04i2_anomalous_transport_representativeness.toml), [thin CLI](../experiments/benchmark_v04i2_transport.py), [reusable calculations](../src/ssta_model/anomalous_transport_benchmark.py).
- [Results](../runs/scientific_analysis/v04i2_anomalous_transport_representativeness/): independent source factors/components and float-metric sensitivity; bounded converted profiles/C; all native/footprint parts and interactions; exact endpoint/month labels; original O02 weights by reference; covariance, information-loss and exchange-rate/switch diagnostics; strict masks; inputs/identities/software/preservation receipts.
- [Figure1](../runs/scientific_analysis/v04i2_anomalous_transport_representativeness/figures/figure_1_gradients_and_scale.png): independent fields, selected gradients and actual alignment. [Figure2](../runs/scientific_analysis/v04i2_anomalous_transport_representativeness/figures/figure_2_controlled_operators.png): native/footprint differences, depth and paired exchange. Both inspected; PNG/PDF. Grey/absent points unsupported, not zero.98th-percentile display colours only; no numerical clipping.

**V04-I2 complete; stop.**
