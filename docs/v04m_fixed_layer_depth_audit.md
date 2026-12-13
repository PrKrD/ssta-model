# V04-M — Fixed-layer depth representation feasibility audit

## Decision — 13 December 2026

**GO for a separately authorized, physically linked interpolation sensitivity; not
an expectation that interpolation repairs adequacy. No integration is authorized
by this report or executed in V04-M.** Exactly one recommended next research action
is the controlled historical design below. Retain annual24, V02-R, original gamma,
kappa, CNES/E3, bilinear production H and the single fixed-layer architecture.
L0/L_control remain completed long-history diagnostic evidence, not a promotion.

V04-L completion/publication was checked against its completion receipt and both
local HEAD and remote main at `6216ba01143d74547af30441db5eb58af6d90dd8`.
Its principal conclusion is accepted: initialization changes early states materially
but closes only 0.852% of the original deep variance gap. No existing trajectory,
retired artifact or production geometry was regenerated/replaced. Globetest is
read-only. Generated results are retained outside Git under
`runs/scientific_analysis/v04m_fixed_layer_depth_audit/`.

## What uncertainty is tested

This contrast tests **spatial interpolation/representation** of the same source.
It is not a comprehensive H uncertainty interval, an optimization, evidence that
one mapping is physically true, or a test of the whole fixed-layer architecture.
Uncertainty in the MLD climatology (sampling, criterion, epoch and errors), the
late-winter definition, and the structural validity of one time-fixed temperature
state remain separate and unresolved. No new dataset or scaled depth was used.

## Source and ordering verification

The retained de Boyer Montégut v2023 source is a 12-month 1° climatology,
`mld_dr003_ref10m_v2023.nc`: density threshold 0.03 kg m−3 referenced to 10 m;
H is metres. Release year is not an observational epoch certification. Original
source coordinates are −89.5…89.5° and −179.5…179.5°. Positive finite monthly
values in mask==1 are maximized **at the source first**; missing months do not
become zeros and n_obs is not a new screening threshold. The 12 actual source
month labels, attributes and exact SHA are in `supplement_v2/source.json`.

Both original preparation kernels were executed read-only. Reconstructed
containing-cell H and accepted bilinear H match the retained native arrays exactly,
including NaNs. Native latitude/longitude coordinates match exactly before array
comparison; no positional regridding assumption is left unchecked. Containing
transfer uses original N/E edge ties and periodic longitude. Bilinear uses positive
valid-ocean corner renormalization on the ERA5 ocean target, no nearest fill.
Only outside |latitude|>89.5° are original active containing values retained.

Current ordering is source maximum → native interpolation → physical-area
aggregation Hc=ΣAH/ΣA. It is not maximum of interpolated monthly maps, nor
interpolation of computational aggregates. These nonlinear/masked operations need
not commute. Original containing preparation uses source maximum → containing
transfer → the same current computational aggregation. No alternative ordering
was substituted. The mask is the original ERA5 ocean/active domain, not newly
finite H activation. There is no independent bathymetric depth truncation in this
preparation: source ocean/missingness and original polar restrictions are retained,
not falsely described as a bathymetric consistency proof.

## Native and computational representation

All differences below are containing minus bilinear. Relative differences divide
by bilinear H. Paired distributions retain original shallow <50 m, intermediate
50–150 m and deep ≥150 m classes; alternative classes appear only in transition
matrices. Original physical area and original AH volume weights are separate.
Weight sums labelled area_m2 in the preliminary volume-weighted product were
incorrect metadata, not changed numbers. The immutable originals remain; corrected
units are in `physical_metrics_v1.json`, native comparison v2, and
`linked_transport_diagnostic_units_v3.json` (volume sums m³; face counts unitless).

| Hemisphere | H difference RMS m | Relative H RMS | Relative H mean | Lost active depth cells |
|---|---:|---:|---:|---:|
| north | 11.428112 | 6.039315% | -0.011369% | 0 |
| south | 8.843866 | 5.071886% | -0.360468% | 0 |

No original active finite-positive depth is lost in either hemisphere. New depth
support is not used to activate cells. Original and alternative class-transition
areas and area/volume distributions (mean, RMS, extrema, p01/median/p99) are in
the compact JSON tables, separately on native and computational geometries.

| Native region, hemisphere | Relative H RMS | Relative H mean |
|---|---:|---:|
| Global, north | 6.0393% | -0.0114% |
| North, north | 6.0393% | -0.0114% |
| North Atlantic, north | 7.1134% | 0.1329% |
| North Pacific, north | 4.5538% | -0.1017% |
| Gulf Stream, north | 7.7334% | -0.1094% |
| Labrador Greenland, north | 10.1186% | -0.1096% |
| Kuroshio, north | 5.9102% | 0.3750% |
| Nordic Seas, north | 9.8015% | -0.4772% |
| Arctic edge, north | 6.3011% | -0.3805% |
| Mediterranean, north | 7.5267% | 0.0434% |
| Black Sea, north | 5.4659% | -0.2082% |
| high_current_original_upper_decile, north | 8.5710% | -0.4242% |
| polar_retention, north | 0.0000% | 0.0000% |
| Global, south | 5.0719% | -0.3605% |
| South, south | 5.0719% | -0.3605% |
| South Atlantic, south | 4.7286% | -0.2498% |
| Southern Indian Ocean, south | 5.4004% | -0.3679% |
| Brazil Malvinas, south | 6.1435% | -0.3052% |
| ACC, south | 5.3403% | -0.0790% |
| Antarctic edge, south | 6.1287% | -0.7895% |
| high_current_original_upper_decile, south | 6.8971% | 1.0563% |

`relevance_v1/relevance_and_response.json` additionally separates the computational
active domain, common transport core, unsupported active fringe, core cells
adjacent to exterior/noncore support, and the original upper-decile obduction
rate. Native high-current upper deciles use unchanged original CNES speed.
Regions and fixed original classes are descriptive, not fitted selections.
Boundary-adjacent is a grid-neighbour classification, not a causal boundary
influence radius. Face support remains unchanged, including artificial openings;
unknown fringe transport is not assigned zero physical circulation.

## Thermal consequences and retained-forcing response

With unchanged rho=1025 kg m−3, cp=3990 J kg−1 K−1 and
gamma=16.072239642825945 W m−2 K−1:

- V=AH and thermal inertia rho cp H change in direct proportion to H.
- The turbulent and anomalous Ekman heating tendency per prescribed W m−2 is
  1/(rho cp H). Both change inversely with H; no atmospheric coefficient, PC,
  stress product or background surface-temperature gradient was changed.
- Relaxation rate is gamma/(rho cp H); timescale is rho cp H/gamma.

`physical_metrics_v1.json` reports absolute dimensional distributions of each,
as well as changes in H u_geo and H v_geo (m²/s) and Ekman velocities M_Ek/H
(m/s). Holding M_Ek fixed is essential: Ekman depth-integrated transport does not
scale with H. Local thermal and circulation effects must not be conflated.

The local harmonic slab transfer is
G(ω)=[gamma+i ω rho cp H]−1, K per W m−2. Native response-amplitude comparisons
at 0.5,1,5,10,20 years are retained for every native region and original class.
At zero frequency it is independent of H; at high frequency amplitude approaches
1/H. These are bounded analytical diagnostics, not coupled forecasts or bounds.

A second diagnostic conditions on the actual 479 retained monthly applied
annual24 turbulent plus anomalous Ekman tendencies from L0. Convert the original
volume-averaged K/day tendencies to equivalent effective-layer W m−2 using
original rho cp H_eff/86400; retain their signed sum before Fourier power.
Apply G to its demeaned monthly spectrum with unchanged coefficients, no refit.
The real-FFT one-sided Parseval weights and 12-month/year convention are explicit
in the tracked code. This is a local **effective-H footprint approximation**,
not a substitute for native transport, observation quadrature or a simulated
alternative trajectory. No existing obduction is silently added as scalar damping.

| Original effective-H group | Original slab energy K² | Alternative slab energy K² | Area mean relative energy change | Relative-change RMS |
|---|---:|---:|---:|---:|
| all | 0.09823372 | 0.09873271 | 0.2414% | 2.3517% |
| shallow | 0.16851828 | 0.17335916 | 1.6281% | 3.0149% |
| intermediate | 0.10002895 | 0.10061113 | 0.3015% | 2.0566% |
| deep | 0.08544419 | 0.08522927 | -0.0788% | 2.9509% |

These energies are not predicted model variances or variance-gap corrections.
The small deep aggregate change gives no basis to claim interpolation explains
its large deficit. Spatial correlation of |relative effective H change| with the
original-target Argo−L0 local variance deficit is 0.112784.
This is a descriptive common-original-support association, not causal evidence;
H, circulation, fronts and observation support covary.


### Compact dimensional thermal/transport table

Signed means and RMS use original physical area and common active native support.
Absolute native volume change is ΣAΔH, not the area-weighted mean of cell-volume changes.

| Hemisphere | Total ΔV m³ | Inertia Δ RMS J m−2 K−1 | Surface timescale Δ RMS days | Surface rate Δ RMS s−1 | Ekman velocity Δ RMS east/north m s−1 |
|---|---:|---:|---:|---:|---:|
| north | 1.28761e+13 | 4.673812e+07 | 33.6574 | 4.762027e-09 | 0.0003464683/0.0004358509 |
| south | -4.909123e+13 | 3.61692e+07 | 26.0465 | 2.203607e-09 | 0.0003423061/0.000414236 |

| Hemisphere/original H class | ΔH area RMS m | Relative H area RMS | Relative H original-volume RMS |
|---|---:|---:|---:|
| north/all | 11.4281 | 6.0393% | 6.8520% |
| north/shallow | 2.31163 | 6.5628% | 6.4158% |
| north/intermediate | 4.95892 | 5.3388% | 5.3471% |
| north/deep | 28.83 | 8.2186% | 8.8983% |
| south/all | 8.84387 | 5.0719% | 5.2699% |
| south/shallow | 2.71648 | 6.4443% | 6.3304% |
| south/intermediate | 4.85889 | 4.5896% | 4.5085% |
| south/deep | 14.343 | 5.8959% | 5.9325% |

## Transport, exchange and diffusion

The established native shared-face construction and coarse aggregation were run
temporarily for each H, never installed. Accepted bilinear H, area, active/core
and both face arrays reproduce original E3 within declared float arithmetic
checks. Alternative support is identical (zero gained/lost core cells).
Shared faces have one signed flux with the opposite cell sign. Geostrophic
layer transport changes with H, while original Ekman depth-integrated transport
is fixed. Divergence is recomputed from **total** shared face transport before
positive parts are taken; exchange is never scaled independently.

The authoritative identity remains

`V*dTdt = -sum(F_out*T_face) + B_up*T_base - B_down*T_cell`,

`D=sum(F_out); B_up=max(D,0); B_down=max(-D,0)`.

Upward inflow is POSITIVE; rates are lambda=B_up/(AH). Constant-tracer conservative
and gradient forms both vanish exactly in these checks. Volume pairing residual
is at floating roundoff (3.73e−9 m³/s north); gross up need not equal gross down
because artificial boundaries carry net volume. No state was advanced.

| Hemisphere | Up Sv original→alternative | Down Sv original→alternative | Sign-change area | Original gross exchange in sign-change cells | Conductance relative RMS | Laplacian Frobenius change |
|---|---:|---:|---:|---:|---:|---:|
| north | 338.991→372.916 | 348.264→383.338 | 7.250% | 2.774% | 4.496% | 4.158% |
| south | 587.446→713.529 | 603.412→729.033 | 10.671% | 5.785% | 3.738% | 2.606% |

Sign counts alone exaggerate some effects: reversed cells have original median
|D| about1438/2595 m³/s north/south, with p01 only8.72/27.18 but p99
81763/120808 m³/s. Their original |D|/V medians are7.82e−9/9.71e−9 s−1
(~4.05/3.27 yr), while p99 is3.07e−7/3.48e−7 s−1 (~38/33 days).
Thus many changes are slow/near-zero, but a consequential local tail remains;
no arbitrary cutoff was imposed. They carry only2.77/5.78% of original gross
exchange, versus7.25/10.67% of area. Alternative shares are3.07/6.09%.

Diffusion reuses native harmonic face H, projected conductance and shared polar
DOF. Conductance differences use equal **face-count** weights, not physical area;
cell diagonal/mass rate differences use physical area. Their relative RMS is
2.282%/1.286% north/south. Laplacian row-sum conservation is also checked via
exact zero uniform-tracer exchange. The dimensional symmetric L and mass both
change; implicit M+dt L/2 and surface/exchange diagonals must be rebuilt, not
just RHS heating. Zero-diagonal isolated DOFs have undefined relative diagonal
changes and are excluded only from that statistic; they are not lost active cells.

Maximum absolute advective rate changes6.038e−5→6.366e−5 s−1 north and
6.699e−5→6.450e−5 south. Existing CFL≤0.25 adaptive substeps would therefore
need fresh validation; a half-day is a maximum coupling step, not a claim that
its unsplit advective CFL is acceptable. No linear solve/time step was executed.


### Linked transport strata on original computational classes

The additional compact `stratified_linked_transport_v1.json` reports H, east/south
face transport, divergence, lambda and CFL-rate changes for every established
region/front, original depth class, upper-decile current/obduction class and
actual saved artificial-boundary-adjacent mask. Coarse original speed is the
physical-area average of native CNES speed using verified original block mapping;
thresholds use original common-core area, not alternative outcomes. This actual
open-face boundary class is distinct from the broader neighbour-to-noncore class
in the initial relevance table. All transport strata use identical common core.

| Hemisphere/original class | Gross upward original→alternative Sv | Sign-change area fraction |
|---|---:|---:|
| north/original_deep | 171.766→188.270 | 9.175% |
| north/original_high_current_decile | 127.512→146.779 | 11.263% |
| north/original_rapid_obduction_decile | 245.849→256.966 | 2.844% |
| north/actual_artificial_boundary_adjacent | 35.539→38.666 | 6.587% |
| south/original_deep | 329.720→409.511 | 12.289% |
| south/original_high_current_decile | 210.943→291.825 | 17.926% |
| south/original_rapid_obduction_decile | 391.526→437.990 | 4.603% |
| south/actual_artificial_boundary_adjacent | 23.727→27.170 | 9.715% |

## Observation-target feasibility

Theta_H=integral[-H,0](theta dz)/H changes when H changes. Retained O01 native
spherical overlap areas are reused, with alternative **native** H on each
contribution: volume weights are A_overlap H, not area-only weights or an
integral evaluated at effective H. Original and alternative effective-H
classifications/transition areas are separately retained in the support table.
Pressure is dbar positive down, converted by GSW z_from_p at each latitude.
Original constant shallow-surface extension, linear trapezoids and lower-bound
brackets are unchanged; no deep extrapolation, partial-layer renormalization or
missing-profile filling is allowed. All58 supplied levels are available to the
support check; no new archive/cube was generated.

Existing raw historical T/SP mean+anomaly support was checked over all180 months,
requiring every positive-weight level. Original O01 common support contains
22052 footprints. Alternative loses **4**, area **13,424,098,115 m²**, and gains
**5** outside original common support within existing native overlaps. Gains
are feasibility candidates, not an accepted expanded O02 product. Paired
volume sums are2.5623969211e16→2.5611156933e16 m³ (~−0.050%).

The feasibility pass checks finite T/SP and nonnegative SP with required brackets;
full GSW conversion is performed only for the six predeclared representative
profiles. Thus numerical thermodynamic conversion of a complete alternative
product remains a required gate, not certified here. The original source's
historical in-situ ITS-90/PSS78 interpretation remains explicitly qualified.
Source bathymetry/mapping masks are not invented new Boolean exclusions; the
original physical finite-profile rules and geographical extent remain authoritative.

Sample selection was frozen before outcomes: minimum original flattened Argo
ID per original effective-H class × Gulf Stream/Kuroshio/ACC frontal versus
nonfrontal boxes, all180 months. This deterministic sample is all Southern
Hemisphere; it spans the prescribed regimes but is not hemispherically
representative and does not bound extremes. Conversion uses reconstructed
absolute T and SP before pt0, then native-volume quadrature and own full-record
calendar climatology. No complete alternative target or EOF was built.

| Argo cell | Latitude | Longitude | Original→alternative effective H m | Absolute difference RMS K | Deseasonalised difference RMS K |
|---|---:|---:|---:|---:|---:|
| 7304 | -44.5 | -75.5 | 40.527→40.210 | 0.002285 | 0.000361 |
| 5863 | -48.5 | -76.5 | 46.650→44.933 | 0.021307 | 0.004153 |
| 7200 | -44.5 | -179.5 | 123.793→126.832 | 0.052536 | 0.004264 |
| 0 | -64.5 | -179.5 | 115.482→120.232 | 0.031914 | 0.012888 |
| 7203 | -44.5 | -176.5 | 170.839→174.877 | 0.036546 | 0.003200 |
| 49 | -64.5 | -130.5 | 152.291→155.823 | 0.017736 | 0.004284 |

All six are complete under both operators. Comparing an alternative-H model
directly against original-H Argo generally mixes different physical quantities,
weights and supports. A later sensitivity must reconstruct its target and also
retain a common-physical-support comparison; numerical target differences cannot
be called improved dynamics. Effective H is only a reporting classifier.

## Materiality, interpretation and exactly one next action

The contrast is modest in native H RMS (~5–6%), still smaller after overlap
aggregation (effective-H relative RMS2.23% on original Argo support). Local
frontal/high-current tails and exchange changes are not negligible: gross
southern upward exchange rises21.5%, despite little aggregate thermal response.
This justifies a controlled **circulation/representation robustness** question,
not a proposed cure for deep underenergy. Deficiencies in deep layers alone do
not implicate H. Associated spatial changes are weakly correlated and confounded.

Context is retained rather than refitted: L0 deep variance0.022883 versus
Argo0.159940 K²; J2 lower gamma raises deep variance only to0.025271 and worsens
persistence/structure. B1 prescribed subsurface anomalies raise deep variance
77.4% but do not validate an autonomous source. B0/D0 global variance0.042920/
0.066085 and B1/D1 0.053469/0.073237 K² show forcing and subsurface sensitivity
without resolving adequacy. O02 dependent five-year Argo local-variance range
0.18119–0.22747 K² is descriptive window variability, not a confidence interval.
Legacy573-month diffusion-only containing/bilinear comparison found small
hemispheric changes; it did not test current CNES/E3 paired exchange or Argo targets.

V04-L matched180-month >7yr energies Argo/L0=0.040709/0.013244 K²,
1–7yr0.069670/0.029020 and subannual0.095583/0.008973. Full479-month L0/control
>7yr power0.012483/0.032506 demonstrates large coupled/control long-timescale
contrast, not just local surface inertia. The deep control's near-agreement with
Argo >7yr is NOT validated low-frequency skill: the matched180-month record has
only **two** such Fourier bins, with substantial period/trend dependence.
Initialization, damping, prescribed source and interpolation diagnostics do not
uniquely identify missing physics; no composite score or fitted correction exists.

**Exactly one recommended next research action:** seek separate authorization for
one B0-matched February2008–January2013 containing-cell full/control historical
pair, with all linked H-dependent products and observational targets reconstructed
consistently. Reuse accepted B0/control as the bilinear counterpart, so no reference
rerun is needed. This is the minimum existing controlled window; do not extend to
another long history merely to obtain apparent low-frequency validation.

Before any integration, reconstruct alternative native/coarse volumes, mean
geostrophic transport, fixed-M_Ek velocities, total faces, paired exchange and
harmonic diffusion using these verified kernels. Rebuild alternative overlap
volume weights and qualified potential-temperature target/calendar anomalies on
existing data, with full all-time GSW/coverage checks. Hold original forcing
fluxes/stresses/maps/PCs, background gradient, gamma, kappa, rho, cp, coastline,
polar policy and architecture fixed. Use an independently matched alternative-H
transport-free control and its own continuous boundary reservoir; zero start on
the original date. Do not compare alternative-H against original-H targets as if
identical. Report original-class and alternative-class results separately,
common-support paired results plus support changes, same-date/endpoints,
absolute variance/spectra/EOF/persistence/structure and target-only differences.
Keep full versus control contrasts separate from H thermal response. Require
original physical budgets, constant-tracer/mass pairing, CFL and bounded numerical
refinement acceptance; no parameter fit or automatic promotion. This design is
specified only, not prepared as production or executed here.

Regardless of its outcome, MLD sampling/criterion uncertainty, climatology-max
versus true winter maximum, surface-current depth representativeness, fixed versus
seasonal mixing/entrainment, missing vertical structure, SST-derived feedback
versus layer feedback and surface proxy background gradient remain unresolved.
A small interpolation response cannot validate the fixed-layer architecture; a
large response cannot establish which mapping is physically correct. No arbitrary
H multiplier or automatic sequence of alternative depths is recommended.

## Reproduction, resources, verification and evidence

Tracked thin entry points (run from project root, existing destinations refuse
overwrite in the main calculation stages):

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python experiments/audit_v04m_linked_geometry.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python experiments/audit_v04m_depth_targets.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python experiments/audit_v04m_relevance.py
.venv/bin/python experiments/audit_v04m_physical.py
.venv/bin/python -c "from ssta_model.analysis.fixed_layer_relevance_audit import stratified_transport; stratified_transport()"
.venv/bin/python experiments/verify_v04m_preservation.py
```

The tracked package contains calculations, not model-state stepping. The initial
transport script remains immutable in the run tree; its logic is now tracked
with added diffusion and reversal diagnostics. The first target audit failed on
an incorrect ocean-mask Dataset argument before comparisons; its log/source
metadata remain. Corrected v2 reproduces source H exactly. Formatting/package
refactoring after execution does not change calculation definitions; final source
identities are recorded separately from original evidence. Preliminary weight
labels are superseded explicitly, not silently rewritten.

Actual free capacity before supplementary execution:30,681,325,568 bytes;
planned total retained ceiling500MB, processing estimate300–1800s and RAM2GB
are estimates, not measured peaks. Compact maps/tables are about20MB; final
actual retained bytes/free capacity and source/product hashes are in the local
completion receipt. No full native forcing cube, duplicate profile archive or
alternative production product exists. Exactly two figure families: linked
representation/transport and target/geographical relevance, PNG outputs in
`relevance_v1/`. Original negative findings and historical source versions remain.

Focused tests passed26 cases before adding the unit/slab test; final full software
suite passes631 tests. Full Ruff lint/format and final preservation outcomes are
bound in the completion receipt. The established M02 check retains all45360
nonincidental required fingerprints and separately verifies the same six exact
non-scientific .DS_Store versions. The old broad inventory is not called passing.
Original manifests, retirement ledger, L0/L_control and historical documents remain
immutable; exact successor-document hashes are accounted separately. Publication
uses explicit-path staging, staged-diff inspection and normal push only; exact
commit and verified remote result reside in the local completion receipt.

Figure colour limits are symmetric per-panel 99th absolute percentiles (hemispheric scales differ); this display saturation never clips quantitative results. Both saved figure families were visually inspected. `relevance_units_v2.json` separately corrects the preliminary relevance table’s original-volume metadata; original files remain unchanged.
