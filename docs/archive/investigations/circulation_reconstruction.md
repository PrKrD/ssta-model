# Recovery and reproduction of mean ocean circulation

**28 November 2026 — investigation and offline diagnostics only.** This follows
[the partner-file audit](partner_circulation_audit.md), which contains the full
array inventory, units caveats and original script walkthroughs. No partner
file, selected model H, ERA5 mask, forcing, solver, API or frontend was changed.
No SST integration or dataset download was performed.

## 1. Findings and their strength

| Question | Result |
|---|---|
| Are the partner velocities from the recovered Maximenko MDT? | **Yes, numerically established.** Both velocity components, including NaN masks, reproduce exactly from the local original. This establishes data lineage, not who ran/copied the calculation. |
| Does today's `globetest` velocity pipeline reproduce that archive? | **No.** It has different constants, coastal derivatives, periodic handling and equatorial reconstruction. The archive is an earlier, simpler numerical method. |
| Can either mean-stress archive be reproduced from the available monthly ERA5 source? | **Not with the seven tested equal-month periods or the full-record day-weighted mean.** High correlations are insufficient to establish a match. The partner's period and processing remain unknown. |
| Can the Ekman products be reproduced from their saved stresses? | **Yes.** Old unmasked and new ocean-stencil products reproduce exactly; old ocean-stencil values agree to roundoff with the same mask. |
| Can archived geostrophic subduction be reproduced? | **Yes, from its stored H/u/v.** Cyclic spherical flux divergence reproduces all 115,473 unique-longitude valid cells to roundoff. The precise upstream float32 velocity processing is still unresolved. |
| Can a conservative diagnostic be computed using our selected H? | **Yes, on supported extratropical cells.** A separate finite-volume calculation closes its supported-subset transport budget to floating-point precision. This does not validate physical coastal boundary conditions. |
| Is the partner's total reproduced end to end? | **No.** Its saved algebra is exactly `S_geo − w_Ek`, and its wind component is identified. Its two geostrophic components and additional mask are not explained by the supplied current inputs/script. |
| Are these fields ready for the whole existing SST domain? | **No.** Native-grid strict interpolation leaves 28.01% of northern and 13.17% of southern active area without complete velocity support. No unsupported cells were filled. |

The most useful recovered material is the original MDT, the two stress archives
as conditional inputs, the independently reproduced Ekman operator, and the
shared-face finite-volume construction. The precombined total and the purported
Holte-versus-de Boyer comparison should not enter the model.

## 2. Sources recovered and reference code

The original workspace is `/Users/keisha/Desktop/globetest`. Its inspected Git
revision is `f3fb7ef74073ab21adeb0b186fdd4b01cc774795`. The scientific files below
were read without modification; its unrelated existing `.gitignore` change was
left alone. Scientific-source hashes, partner hashes, software versions and
implementation hashes are saved in the local
[reconstruction record](../experiment_evidence/runs/circulation_reconstruction/reconstruction.json).

| Source in old `backend/data/` | Bytes | Confirmed contents and interpretation |
|---|---:|---|
| `Maximenko_dyntopo.nc` | 842,432 | `MDOT(TIME=1,LAT=289,LON0_720=721)`, float32; long name explicitly says cm. Latitudes −66.5…77.5° at 0.5°, longitudes −180…180° at 0.5°. Fill values decoded to NaN; divide heights by 100 to obtain metres. |
| `3fa99ca792816ec2a9b65bf822235b4a.nc` | 3,770,364,858 | Monthly `avg_iews`, `avg_inss`, plus two heat-flux variables. Only stresses were read for calculations. 574 months, January 1979–October 2026, stamps at 06:00, 721×1440 native ERA5 grid. Stress float32, **N m⁻²**, GRIB IDs 235041/235042, `stepType=avgad`, source stream `moda`. |
| `bea33c89038e10d15ddb0fa02b351c62.nc` | 66,951,813 | Monthly copies of ERA5 land fraction, January 1979–October 2026. Not needed to replace the current single static mask. |
| `mld_dr003_ref10m_v2023.nc` | 6,355,080 | The old MLD source is available, but no new H product was prepared. Diagnostics read the currently selected processed bilinear H. |

Other old-workspace NetCDF headers inspected: `2374cdda86a09cf96f159388ce2d78e1.nc`
contains MSLP (1940–October 2026); `2378ba0bac1d7c7c0b8ba0d0eb0a1b0b.nc` contains
radiation, and `4ce986d5d1797bb6bdf08ae938bda114.nc` SST/sea ice (both
1979–October 2026). None is an alternative original stress record. The destination
raw directory contains MLD and SST, not another stress time series.

SHA-256 of recovered MDT:
`1395a58e6b7bd2c8c3e3a483099378f9a1df4b9c72db91e41f68d480597df47b`.
SHA-256 of recovered monthly stress/heat file:
`7da8a41a9e3878db7abb221e9039e89436cd915d7afe02950146faa5340e8144`.

The MDT file has `history: FERRET V6.5 12-Jan-13`, CF-1.0, and a single TIME
label of 1992-01-01. It does **not** encode a full averaging interval or product
DOI. The 1992–2002 Maximenko/Niiler identification is consistent with the stated
source and the [authors' original description](https://doi.org/10.1029/2003GL018628),
which describes a 1992–2002 time-mean sea level. The decisive link to this local
file is the exact numerical velocity reconstruction, not that bibliographic
identification or the grid alone. A distributor/version record would still
improve external provenance.

Inspected reference files, pinned to that old revision:

- [backend README](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/README.md): current pipeline and explicit boundary policies.
- [dyntopo.py](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/app/dyntopo.py#L27): loader; lines 50 onward use cyclic/one-sided gradients.
- [velocity.py](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/app/velocity.py#L46): ordinary/beta-plane blending.
- [subduction.py](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/app/subduction.py#L48): conservative spherical fluxes and categorized boundary budget.
- [ocean_fields.py](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/app/ocean_fields.py#L36): old pipeline wiring, including its MLD-derived ocean mask.
- [atmospheric guide](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/MSLP_SURFACE_REGRESSION.md#L156): explicit stress identifiers/units; equal-month regression conventions. Regression documentation does not establish the partner mean archive's averaging period.

Old Git history was also inspected, including `aa326d2` (initial velocity globe),
`78019eb` (experimental equatorial estimates), and `10f5eb7` (conservative
subduction). Even the initial globe's gradient helper already differs from the
partner's exact point-gradient method. No specific generating commit or author
for the NPZ archive has been proved.

## 3. Velocity reproduction and dateline diagnosis

The recovered exact method is implemented independently in
[legacy_geostrophy](../../../src/ssta_model/analysis/circulation.py#L46):

\[
f=2\Omega\sin\phi,\quad
u=-\frac{g}{Rf}\partial_\phi\eta,\qquad
v=\frac{g}{Rf\cos\phi}\partial_\lambda\eta.
\]

Here η is MDT in metres, φ and λ in radians, `R=6371000 m`,
`g=9.81 m s⁻²`, `Ω=7.2921×10⁻⁵ s⁻¹`. The source is promoted to float64 before
centimetre conversion. `np.gradient` uses centred interior and one-sided edge
derivatives; longitude is **not cyclic in this exact legacy reconstruction**.
Rows with |latitude|<3° have missing f. NaN source neighbours propagate separately
into u and v; consequently their masks need not be identical.

Eight combinations of the legacy/current radius, gravity and rotation constants
were tested. The combination above gives:

| Array | Common finite samples | Samples with differing validity | RMS difference (m s⁻¹) | Maximum difference |
|---|---:|---:|---:|---:|
| u | 119,775 | 0 | **0** | **0** |
| v | 120,773 | 0 | **0** | **0** |
| speed = hypot(u,v) | 118,521 | 0 | 2.518×10⁻¹⁸ | 1.110×10⁻¹⁶ |

Thus the archive is demonstrably derived from these source height values with
this numerical method. Exact copies and independently rerunning the same
method are observationally indistinguishable; the report does not assign an
unrecorded history. `Combined_H_Velocity.u/v` are exact copies of these arrays.

At −180° and +180°, original MDT is exactly equal on all 254 finite rows and
its missing masks also match. u is correspondingly equal at the endpoints.
However, v differentiates from opposite sides: 241 common endpoint values have
RMS difference **0.0147856 m s⁻¹**, maximum **0.0568313 m s⁻¹**, with two
asymmetric finite rows. This is a numerical seam artifact, not two physical
meridians. Counting both endpoints also double-counts area if treated as cells.

For the **new diagnostic**, the +180° duplicate is removed and v is reconstructed
using centred cyclic differences of the original unique MDT. u, constants,
coastal NaN propagation and the ±3° gap are retained. This changes v relative
to the retained legacy array by RMS 0.000330574, maximum 0.0284156 m s⁻¹ over
120,530 common cells; two legacy finite component samples become missing.
A cyclic derivative alone also yields 183 component-only estimates at missing
MDT centres; these are explicitly discarded. The candidate requires the MDT
centre itself to be valid, as well as derivative support. Neither missing
coastal currents nor source-centre gaps are filled.
[periodic_geostrophy](../../../src/ssta_model/analysis/circulation.py#L234) implements
this explicit diagnostic revision; it is not installed in the SST solver.

For comparison, calling today's old-repository reconstruction on its own MDT
loader gives RMS differences 2.64638×10⁻⁵ (u) and 0.000330959 (v) m s⁻¹ on
common cells, adding 9,727/8,732 finite component samples and losing 27/29.
These results cannot be described as an exact copy of today's pipeline.
Equatorial spline estimates and coastal one-sided extensions were **not**
imported into the reconstruction candidate.

## 4. ERA5 stress provenance and unsuccessful reproduction trials

Monthly stresses are mean rates already in N m⁻². No division by 86,400, drag
law applied to mean winds, or conversion from accumulated stress was used.
The source variables explicitly identify eastward/northward turbulent surface
stress; the old atmospheric guide uses east/north positive. The archive stores
no units, averaging dates, retrieval metadata or generating code, so recovering
the source's units does not independently prove that the partner used this file.

Each trial reads the original monthly fields in twelve-month blocks, promotes
to float64, and gives every selected month equal weight. The complete date
sequence is checked for unique contiguous months. The independent day-weighted
trial is explicitly different. Fields are matched at exact coordinates.
Global and ocean-only mean bias, RMS, maximum difference and Pearson spatial
correlation are recorded in the JSON. “Ocean” below means **our lsm<0.5**, with
no coastal erosion; these are unweighted spatial statistics.

Ocean-only RMS reconstruction minus partner, N m⁻²:

| Trial interval | Months | Old τx | Old τy | New τx | New τy |
|---|---:|---:|---:|---:|---:|
| Jan 1979–Oct 2026 | 574 | 0.004174 | 0.002737 | 0.003085 | 0.002137 |
| Jan 1979–Dec 2025 | 564 | 0.004093 | 0.002701 | 0.003046 | 0.002078 |
| Jan 1979–Dec 2024 | 552 | 0.004060 | 0.002712 | 0.003113 | 0.002087 |
| Jan 1979–Dec 2023 | 540 | 0.004055 | 0.002720 | 0.003071 | 0.002080 |
| Jan 1991–Dec 2020 | 360 | 0.004208 | 0.002597 | 0.002728 | 0.001782 |
| Jan 1981–Dec 2010 | 360 | 0.004185 | 0.003408 | 0.004402 | 0.002903 |
| Jan 1992–Dec 2002 | 132 | 0.005899 | 0.004496 | 0.005798 | 0.004090 |
| Jan 1979–Oct 2026, day weighted | 574 | 0.004189 | 0.002732 | 0.003087 | 0.002145 |

The full record follows the documented local source interval; complete-year
truncations test incomplete-last-year sensitivity. The two thirty-year periods
and the MDT interval are **trial assumptions**, not documented partner periods.
There is no evidence supporting a 1940-start stress mean in the available file;
the 1940-start local record is MSLP, not stress.

For the full equal-month trial, ocean correlations (old τx, old τy, new τx,
new τy) are 0.9992625, 0.9962025, 0.9994628, 0.9977266. They demonstrate strong
similarity, not successful reproduction. Differences are far larger than
float32 rounding. No fitted scaling or offset was applied to force a match.
The old/new archive differences themselves have global RMS 0.00612343 (τx)
and 0.00448598 (τy) N m⁻²; identical file size is not duplication.

Full-record trial details (reconstruction minus partner; bias/RMS/maximum in
N m⁻²; 1,038,240 global and 686,392 ocean samples in every row):

| Archive/component | Global bias | Global RMS | Global max abs | Global correlation | Ocean bias | Ocean RMS | Ocean max abs |
|---|---:|---:|---:|---:|---:|---:|---:|
| Old τx | +0.00115223 | 0.00644108 | 0.34471844 | 0.99786034 | +0.00124536 | 0.00417357 | 0.18564152 |
| Old τy | +0.00002694 | 0.00522482 | 0.56461086 | 0.99614127 | −0.00017453 | 0.00273718 | 0.05754814 |
| New τx | +0.00047827 | 0.00375217 | 0.13619572 | 0.99938756 | +0.00026883 | 0.00308534 | 0.04404740 |
| New τy | −0.00006867 | 0.00277957 | 0.06031811 | 0.99895705 | −0.00014166 | 0.00213741 | 0.04934127 |

[Stress discrepancy maps](../experiment_evidence/runs/circulation_reconstruction/stress_discrepancies.png)
show the spatial structure of full-record-minus-archive differences with the
same ±0.015 N m⁻² display limits. Raw differences remain unclipped in the
arrays/statistics. These comparisons do not distinguish a different sampling
period, source revision or undocumented processing. The partner must provide
the actual dates, source request/version and mean-building code before either
archive can be called a recovered ERA5 climatology.

## 5. Ekman transport and pumping

[The independent kernel](../../../src/ssta_model/analysis/circulation.py#L93) uses

\[
M_x=\frac{\tau_y}{\rho_0 f},\quad
M_y=-\frac{\tau_x}{\rho_0 f},\quad
w_{Ek}=\frac{\partial_\lambda M_x+
\partial_\phi(M_y\cos\phi)}{R\cos\phi}.
\]

The density is the partner/model value 1025 kg m⁻³; R and Ω above preserve the
partner reconstruction. `M` has dimensions m² s⁻¹; spherical divergence has
m s⁻¹. Positive w means upward motion/transport divergence, so it enters
positive-downward subduction with a minus sign. Longitude differences wrap;
latitude differentiation respects the descending ERA5 coordinate order.
Differentiating τ/f includes the variable-f term; replacing this with
`curl(τ)/(ρf)` is a different calculation.

For faithful reproduction, f is missing outside 10≤|φ|≤85°. Differentiation
then loses the cutoff-adjacent rows; finite unmasked results occupy
10.25≤|φ|≤84.75°. This diagnostic cutoff is **not** a change to the SST model
mask, and the pole is not extrapolated. A later justified high-latitude
calculation could reconsider the 85° cutoff separately.

The partner's [script](../../../data/temp/ekman_pumping_new.py#L60) requires lsm<0.05
at the centre and the four derivative neighbours. Its `Data/` mask path is
incorrect for the supplied flat folder. The script was neither imported nor
executed. Equivalent array operations were used independently.

| Saved output | Recovered inputs/operator | Common finite cells | RMS difference (m s⁻¹) | Validity agreement |
|---|---|---:|---:|---|
| ekman_pumping.npz | old stress, no ocean mask | 861,120 | **0**, exactly equal | Exact |
| ekman_pumping_ocean.npz | old stress, <0.05 ocean stencil | 528,377 | 5.738×10⁻²³; max 6.776×10⁻²¹ | Exact |
| ekman_pumping_new.npz | new stress, <0.05 ocean stencil | 528,377 | **0**, exactly equal | Exact |

Old unmasked versus old masked differences are **only missing support**, apart
from negligible arithmetic roundoff. Both masked versions have exactly the same
validity. Their RMS difference is **5.70095 m yr⁻¹**, entirely from the different
input stresses under the same linear operator, not from masking or a new curl
formula. Their annual arrays use exactly 31,557,600 seconds per year.

### Reference ERA5 mask versus stricter partner mask

The partner's land fractions equal our current processed mask exactly. The
classification counts are 686,392 ocean nodes for <0.5 and 661,443 for <0.05,
a difference of 24,949 **before** the stencil. Keeping <0.5 as reference and
requiring its own four-neighbour stencil gives **550,892** finite pumping nodes,
versus 528,377 for the strict mask: 22,515 additional supported nodes. Values
on common support are exactly unchanged. Missing coastal stencils stay missing.
The reference ocean classification itself is not eroded or overwritten.

| Pumping, reference <0.5 stencil | Mean | RMS | Minimum | Maximum | p1 / median / p99 |
|---|---:|---:|---:|---:|---|
| Old stress, m yr⁻¹ | −0.951 | 83.532 | −6108.751 | 5595.367 | −109.423 / −7.244 / 175.764 |
| New stress, m yr⁻¹ | −1.174 | 85.475 | −6160.956 | 5232.871 | −116.929 / −7.807 / 184.667 |

These are unweighted, finite-node statistics, including the supported tropics
outside ±10°. Broader mask coverage admits very large near-coastal derivatives;
more coverage is not proof of better physics. Land-fraction mixing, sharp
stress gradients and unresolved nearshore processes require review. The raw
unmasked product even retains 294,939 ERA5 land nodes and must not be used as
an ocean product. [Ekman support maps](../experiment_evidence/runs/circulation_reconstruction/ekman_masks.png)
separate gained support from changed values.

## 6. Geostrophic subduction: archived and reconstructed

The required diagnostic is

\[
S_{geo}=-\frac{\partial_\lambda(Hu)+
\partial_\phi(Hv\cos\phi)}{R\cos\phi}
=-\mathbf v\cdot\nabla H-H\nabla\cdot\mathbf v.
\]

H varies geographically and is fixed in time. Dropping `H div(v)` would change
the diagnostic. A depth-integrated transport has units m² s⁻¹; its divergence
has units m s⁻¹, commonly displayed as m yr⁻¹. Positive values describe
horizontal transport convergence/downward export under this convention.

### Archived point-derivative calculation recovered

Using the **stored** H and promoted float32 u/v from
[Geostrophic_Subduction.npz](../../../data/temp/Geostrophic_Subduction.npz), dropping
the duplicate +180° column, applying cyclic centred longitude differences and
`np.gradient(Hv cosφ,φ)` reproduces:

- **115,473** common finite cells on the unique grid, **no validity differences**.
- RMS **5.237×10⁻¹⁹ m s⁻¹**, maximum **1.208×10⁻¹⁷ m s⁻¹**.
- The archive's annual array is exactly S_geo × 31,557,600.

Thus the earlier audit's inferred point-flux operator is now numerically
recovered, including its periodic seam. A nonperiodic longitude derivative of
those archived components agrees in the interior but fails at the dateline
(maximum 5.974×10⁻⁵ m s⁻¹). In contrast, differentiating the original velocity
archive without the cyclic velocity revision produces a different seam again.
The archived geostrophic u/v are not simply casts of that original archive:
cyclic handling explains the major endpoint changes, but remaining small
float32-related differences have not been traced to an original writer.

### New diagnostic using our current H and reference ocean classification

The chosen [north](../../../data/processed/north_surface_h_era5_bilinear.nc) and
[south](../../../data/processed/south_surface_h_era5_bilinear.nc) H files are sampled
at their **exact shared 0.5° coordinate centres**, restricted to inclusive
extratropical domains. No H is reconstructed, substituted, spatially averaged,
or extrapolated. This is an offline 0.5° diagnostic, not a change to the native
0.25° scientific grid. ERA5 <0.5 is sampled at the same exact centres; it is
not the old MLD-derived ocean mask or an area-remapped replacement mask.

On 104,335 unique-coordinate extratropical finite comparisons, selected H and
`Combined_H_Velocity.H` agree **exactly**. Fifty selected-H samples lack partner
H; 49,435 partner-H samples lack selected H (including the intentionally
excluded tropics and different ocean support). Physical H differences do not
explain the common-support legacy derivative comparison.

The diagnostic uses cyclic source-derived geostrophic velocities from section 3.
The cyclic point calculation has 82,115 common samples with legacy S_geo,
RMS difference **1.617×10⁻¹¹ m s⁻¹**, maximum 5.831×10⁻¹⁰. Applying the same
cyclic operator to the legacy H and these same velocities yields exactly the
same point values wherever the selected-H diagnostic is finite. Changes from
the archived S_geo on that support are therefore predominantly the archived
velocity precision/revision, not a switch from Holte to de Boyer H.

### Conservative finite volume and boundary choices

The old [finite-volume routine](https://github.com/PrKrD/globetest/blob/f3fb7ef74073ab21adeb0b186fdd4b01cc774795/backend/app/subduction.py#L48)
uses one shared oriented flux per face:

\[
F_e=\tfrac12[(Hu)_P+(Hu)_E]R\Delta\phi,\qquad
F_n=\tfrac12[(Hv)_P+(Hv)_N]R\cos\phi_n\Delta\lambda,
\]
\[
A=R^2\Delta\lambda(\sin\phi_n-\sin\phi_s),\qquad
S_{geo}=-(F_e-F_w+F_n-F_s)/A.
\]

Its useful conservation property is retained in the new
[offline kernel](../../../src/ssta_model/analysis/circulation.py#L124). The dateline
has one shared cyclic face. However, the old routine uses wet-side transport
at oceanic missing-data faces and open north/south edges. Those values are a
boundary closure assumption, not measurements at the absent neighbour.

The new diagnostic deliberately distinguishes three situations:

1. Two valid ocean cells: arithmetic mean of their depth-integrated transports.
2. A sampled ERA5 physical land boundary: zero normal face flux, explicitly a
   no-through-coast approximation at this diagnostic resolution.
3. A missing ocean transport or an open latitude-domain edge: **unknown face**;
   the adjacent cell's diagnostic is missing. No wet-side extrapolation.

This leaves 84,411 usable transport centres but only **80,092** fully supported
cell divergences; 4,319 otherwise usable cells lack the required faces. The
extra stencil is needed to differentiate, not evidence that their centre
velocities are invalid. The ±20° edges and source-latitude edges are treated as
unsupported open boundaries, not invented coastlines. No full-ocean transport
is inferred across these gaps.

The integral over the supported subset is **−22,686,595.588470135 m³ s⁻¹**;
known outward flux across that subset's boundary is
**+22,686,595.588470142 m³ s⁻¹**. Closure residual is
**7.451×10⁻⁹ m³ s⁻¹**, relative magnitude about 3.3×10⁻¹⁶. The known boundary
includes interfaces to usable cells whose own full divergence is unsupported.
Conservation of this subset is not proof of closure of the missing global
circulation, nor proof that local values are scientifically accurate.

Calling the old routine independently on these same inputs retains 84,411
rates through its wet-side boundary assumptions and closes its own categorized
budget. It is not the preferred strict candidate. Both methods agree on shared
interior construction apart from the old radius 6,371,008.8 versus recovered
6,371,000 m (about 1.38×10⁻⁶ relative difference). The exact old-reference budget
and face counts are in [extra checks](../experiment_evidence/runs/circulation_reconstruction/extra_checks.json).

On **80,091** common FV/point cells, RMS FV−point is **1.85363×10⁻⁷ m s⁻¹**
(**5.850 m yr⁻¹**), maximum **7.01833×10⁻⁶ m s⁻¹** (**221.48 m yr⁻¹**), with
correlation 0.9999437. Finite-volume latitude face cosines/exact areas differ
from point differentiation of centre-cosine transports. Coastal policies and
support also differ. At the two retained edge columns, 330 FV/point samples have RMS difference
1.224×10⁻⁷ m s⁻¹ and maximum 6.007×10⁻⁷ m s⁻¹. These dateline differences
are not a nonperiodic seam: both now use a cyclic longitude operator.

The strict FV field ranges from **−19,842.15 to +20,448.97 m yr⁻¹**, RMS
550.42, median 1.197, p1/p99 −1296.10/+1232.63. The largest absolute retained
value is at 76°N, 5°W. Sharp H/current gradients remain after conservation is
fixed; no clipping or smoothing was applied to scientific values. A numerical
budget test alone cannot make these very large local annual export rates
plausible. Surface geostrophic velocity assumed throughout H, MDT noise,
coastal resolution and fixed-maximum-H interpretation need separate validation.

## 7. Total subduction and limits of reproduction

The candidate is computed only on common finite support:

\[
S_u=S_{geo}-w_{Ek}.
\]

It uses strict FV geostrophic subduction and the **new partner stress** pumping
on the reference <0.5 stencil, sampled at exact shared coordinates. No Ekman
horizontal velocity is inserted into the geostrophic term, so the explicit
vertical Ekman contribution is counted once. The new-stress time mean still
has unresolved observational provenance; “candidate” here means a reproducible
conditional diagnostic, not a validated physical dataset.

There are **80,091** finite total cells, range −19,896.37…+20,398.97 m yr⁻¹,
mean +4.847, RMS 551.53; these are finite-node, not area-weighted means.
[Field maps](../experiment_evidence/runs/circulation_reconstruction/subduction_fields.png) share
±1500 m yr⁻¹ limits for point/FV/total, with a separate ±150 m yr⁻¹ Ekman scale.
Figure saturation does not truncate saved values.

Against the saved de Boyer total, 58,412 cells are common; 21,679 new candidate
cells are absent in the saved total and 16,588 saved-total cells are unavailable
in the candidate. Common-support RMS difference is **1.16724×10⁻⁵ m s⁻¹**
(**368.35 m yr⁻¹**), maximum **4.61190×10⁻⁴ m s⁻¹** (**14,553.44 m yr⁻¹**),
correlation 0.81550. The corresponding geostrophic-component differences are
the same: pumping is identical wherever the saved component is supported.

All **117,879** finite saved wind-component cells match samples of the new
stress/<0.05-stencil pumping exactly. Our reference-mask wind field adds 4,649
samples at this coarse grid but changes no common value. The saved total's
extra geostrophic mask—not a new wind formula—controls its 75,000 total cells.

For both saved branches, `Su = S_geo − w_Ek` holds **exactly** on all 75,000
cells. [combine_subduction.py lines 88–89](../../../data/temp/combine_subduction.py#L88)
instead add w. Its present comparison input has identical “Holte” and “de Boyer”
components and would give 106,729 common cells with new pumping; neither its
mask nor its two distinct saved total branches follow from these supplied
inputs. The plus-sign algebra differs from the saved total by RMS
87.066 m yr⁻¹. The saved total cannot be reproduced end to end from this script.
No Holte reconstruction has been used or asserted.

## 8. Coverage against the unchanged SST active mask

These counts use the primary bilinear-H run's saved `input_valid`, not every
ERA5 ocean node or a newly activated H cell. Northern/southern active counts
are **232,211 / 274,670**. Exact native cell areas provide the area percentages.
Velocities and coarse diagnostics are tested with strict periodic bilinear
interpolation: every positive-weight corner must be finite, no renormalisation
around missing corners, no latitude extrapolation. This is a coverage diagnostic,
not a validated native-grid circulation preparation or integration.

| Field / hemisphere | Supported active cells | Unsupported active cells | Unsupported active area |
|---|---:|---:|---:|
| Both velocity components, north | 113,346 | 118,865 | 28.006% |
| Both velocity components, south | 218,269 | 56,401 | 13.167% |
| Strict FV S_geo, north | 104,360 | 127,851 | 33.421% |
| Strict FV S_geo, south | 210,495 | 64,175 | 16.168% |
| Total S_u, north | 104,360 | 127,851 | 33.421% |
| Total S_u, south | 210,493 | 64,177 | 16.169% |
| New Ekman, reference <0.5 stencil, north | 193,800 | 38,411 | 4.606% |
| New Ekman, reference <0.5 stencil, south | 272,066 | 2,604 | 0.752% |

The MDT latitude range alone excludes **65,058 north / 28,307 south** active
cells, or 5.650% / 5.157% of active area. Remaining velocity gaps are internal
source/missing coastal stencils; coasts cannot be repaired by just declaring
those cells ocean. The quarter-degree polar caps are entirely outside MDT
coverage. No change was made to the diffusion solver's polar treatment.
Ekman gaps include the retained 85° cutoff and invalid coastal stencils. The
partner's stricter mask leaves still more native Ekman gaps, as quantified in
the previous audit (53,499 north / 6,809 south unsupported active cells).

**The current model domain cannot receive complete circulation from these
fields without additional justified source coverage or an explicitly chosen
missing-circulation boundary policy.** None was introduced. In particular,
missing pumping/velocity/subduction is not zero, and a partial-domain total is
not a valid substitute for a full-domain field.

## 9. File classification and proposed storage decisions

All 15 supplied files retain their prior audit SHA-256 hashes. No two whole
files have identical SHA-256. Redundancy below concerns verified numerical
relationships, not filename suffixes or identical compressed sizes. “Source
input” includes retained evidence/code needed to regenerate a calculation;
“unresolved” is not permission to discard something unique.

| File | Bytes | Primary classification | Evidence and disposition |
|---|---:|---|---|
| Geostrophic_Velocity.npz | 2,713,546 | Reproducible intermediate | u/v recovered exactly from MDT; speed to floating roundoff. Keep or archive with the original MDT and recovered method. |
| Combined_H_Velocity.npz | 2,466,176 | Reproducible intermediate | Every array can be recovered exactly from Geostrophic_Velocity (u/v/coordinates) and Geostrophic_Subduction (H). The upstream full-H assembly remains unresolved, so retain the latter archive if removing this redundant merge. |
| Geostrophic_Subduction.npz | 3,347,183 | Unresolved legacy payload; reproducible S component | S reproduced to roundoff from stored H/u/v; source-to-float32 velocity history and endpoint writer remain unresolved. Keep for precision/seam evidence. |
| combine_subduction.py | 3,496 | Source input: inconsistent historical code | Preserve as evidence; plus sign/current inputs do not recreate saved total. Not a production candidate. |
| ekman_pumping.npz | 13,166,828 | Reproducible intermediate; superseded for ocean use | Exact old-stress raw derivative; contains land values. Regenerate only as diagnostic; first deletion candidate after preserving inputs/provenance. |
| ekman_pumping_ocean.npz | 8,090,793 | Reproducible intermediate | Old stress and strict stencil recover values/mask. Needed only as a convenient comparison cache. |
| ekman_pumping_new.npz | 8,090,352 | Current candidate, conditional provenance | Exact revised-stress/stencil output; also reproducible cache. Useful conditional wind diagnostic, not a proved better climatology. |
| ekman_pumping_new.py | 2,788 | Source input: algorithm record | Correct recovered spherical calculation, but import executes writes and mask path is stale. Preserve original evidence; use tested independent kernel for diagnostics. |
| era5_land_sea_mask.nc | 780,600 | Source input; numerical duplicate mask payload | Land fractions/coordinates exactly equal production mask. File metadata/time convention differ; archive for provenance rather than silently deleting a byte-distinct source. |
| mean_wind_stress.npz | 16,630,132 | Source input, unresolved upstream mean | Required for old Ekman reproduction; distinct from new stress, period unknown. Retain. |
| mean_wind_stress_new.npz | 16,630,132 | Source input, unresolved upstream mean | Required for new pumping and saved total wind component. Retain; not reproduced from available monthly trials. |
| holte_H.npz | 228,450 | Unresolved | Restricted ranges/partial-month coverage and unknown source. No demonstrated equality to the corrected file; do not call superseded solely by its name. |
| holte_H_corrected.npz | 877,260 | Unresolved | Different support and values, no original Holte source or independent generator. Preserve as legacy comparison only. |
| holte_geostrophic_comparison.npz | 3,347,852 | Superseded/duplicate comparison claim; unique legacy payload | H branches and S branches each exactly identical, differences zero. Cannot represent independent Holte sensitivity. Its geostrophic values differ from the other legacy output, so archive rather than assume the whole payload is redundant. |
| total_subduction.npz | 3,310,938 | Unresolved legacy output; inconsistent current workflow | Minus algebra and new wind component identified, geostrophic branches/mask not reproduced. Keep as provenance evidence; not a reusable total. |

Proposed actions for a **separate, explicitly authorised cleanup**, with actual
compressed storage savings if the file is deleted locally:

| Proposed item/group | Bytes reclaimable | Consequence / prerequisites |
|---|---:|---|
| Old unmasked Ekman only | 13,166,828 (12.56 MiB) | Loses convenient raw derivative cache; original old stress, constants and method must remain. No observational information is lost by numerical regeneration. |
| Old ocean Ekman only | 8,090,793 (7.72 MiB) | Loses old-mask comparison cache; regenerate from old stress and preserved mask. |
| New ocean Ekman only | 8,090,352 (7.72 MiB) | Loses current comparison cache and direct saved-total wind reference; regenerate from new stress/mask. Keeping this modest cache may be more convenient. |
| All three Ekman caches | **29,347,973 (27.99 MiB)** | Sum of preceding rows, not extra savings. Best demonstrated scientifically reproducible removal group. Numerical equivalence does not guarantee identical NPZ compression bytes. |
| Redundant Combined merge, conditional | 2,466,176 (2.35 MiB) | Preserve Geostrophic_Subduction.H and Geostrophic_Velocity u/v/coordinates; every merged array is then an exact numerical copy. No unique tropical H is lost while those sources remain. |
| Velocity cache, conditional | 2,713,546 (2.59 MiB) | Adds reproducible regeneration work; requires preserving MDT, NaN decoding, legacy method and constants. speed may differ by one ulp. |
| Invalid Holte comparison + unresolved total, archive only | 6,658,790 (6.35 MiB locally if offloaded) | Contains unique unexplained legacy fields. Archive with hashes and report; deleting the only copy would lose unresolved provenance. Moving within this disk saves no total storage. |

No unique stress archive or Holte-labelled source is proposed for deletion.
All classifications leave partner files untouched. The complete folder is
79,686,526 bytes (76.00 MiB); the cache savings are modest and do not justify
losing evidence before the missing provenance is resolved.

## 10. Checks, artifacts and reproducibility

Reusable numerical operations live in
[analysis/circulation.py](../../../src/ssta_model/analysis/circulation.py), independent
of runtime physics and all file I/O. The separate
[reconstruction workflow](../../../src/ssta_model/analysis/circulation_reconstruction.py)
loads sources, hashes protected files, streams stress means, samples existing H,
compares arrays, and writes only diagnostics. The
[thin command](../../../experiments/reconstruct_circulation.py) accepts the recovered
old repository explicitly; the installed SST model has no dependency on it.
No dependencies were added.

```sh
# From the ssta-model root, with its existing scientific environment:
.venv/bin/python experiments/reconstruct_circulation.py \
  --old-repository /Users/keisha/Desktop/globetest --figures
.venv/bin/pytest -q
.venv/bin/ruff check .
```

The first command reads the roughly 3.8-GB compressed original stress file,
without loading its full time cube. Figures require the existing visualization
extra (`matplotlib`). `--cached-stress` is an optional rerun shortcut; cached
mean hashes are then recorded and this mode is explicitly labelled. The final
reported run read the raw monthly source rather than using cached means.

Generated files are all ignored under
[runs/circulation_reconstruction/](../experiment_evidence/runs/circulation_reconstruction):

- `reconstruction.json`: source/implementation hashes, versions, exact-match
  checks, global/ocean stress comparisons, mask support, budgets and coverage.
- Seven `stress_START_END.npz` files: recovered-source trial means, not partner
  source replacements.
- `ekman_old.npz`, `ekman_new.npz`: raw Mx/My in m² s⁻¹, raw and two masked
  upward pumping fields in m s⁻¹, ERA5 coordinates. Raw transport and raw pumping
  include land-node calculations for archive reproduction; only the explicitly
  ocean-masked pumping fields are ocean candidates. Raw land values are not
  interpreted as ocean transport.
- `subduction.npz`: exact-sampled existing H (m), source-derived u/v (m s⁻¹),
  point/FV S_geo, w and total (m s⁻¹), areas (m²), reference ocean classification.
- `stress_discrepancies.png`, `ekman_masks.png`, `subduction_fields.png`: no
  coastline or dataset downloads required. All statistics retain finite raw
  extrema even where colour scales saturate.
- `source_checks.json`, `stress_checks.json`, `extra_checks.json` and associated
  safe diagnostic scripts/logs: the independent investigation, current-old-code
  comparison, old FV boundary-budget comparison and input-integrity evidence.

[Focused tests](../../../tests/test_circulation.py) cover nine controlled cases:
zero stress; constant eastward stress with variable-f spherical pumping;
cyclic analytic differentiation and duplicate-endpoint rejection; constant H
with nondivergent zonal flow; variable H with a sinusoidal known slope;
downward subduction sign/common support; missing-ocean versus physical coast;
strict interpolation and explicit endpoint removal; cyclic geostrophy; and
nonzero shared-face conservation with a missing patch across the dateline
(several assertions share a test). In particular, **constant stress need not
produce zero pumping** because f and spherical geometry vary with latitude.

The actual dataset checks and exact reproduction results above are separate
from these synthetic tests and from unresolved provenance hypotheses. Final
validation: **92 Python tests passed**, including all existing numerical solver
tests and the nine new diagnostic tests; **Ruff passed**. All protected source,
processed input and partner hashes were unchanged. No generated scientific
product or figure is committed.

## 11. Remaining questions and the next milestone

Ask the partner for:

1. The retrieval request, dataset identifiers/version and exact start/end months
   used for each mean stress archive. Were monthly means equally weighted,
   day-weighted, seasonally selected, or combined across record segments?
2. The mean-stress generation script and any unit conversions, masking,
   smoothing or regridding before saving. Neither archive has these metadata.
3. The original velocity/subduction writer, specifically the float32 promotion,
   cyclic seam revision and duplicated-endpoint export. Source-to-original-u/v
   is recovered; source-to-archived-subduction-u/v is not exact yet.
4. The generating version of the saved total's two geostrophic components and
   75,000-cell mask. The supplied current comparison cannot supply them.
5. The genuine Holte input file, product version, field definition, dates and
   month-selection code. Identical comparison branches establish no independent
   Holte sensitivity; our selected de Boyer H remains fixed.
6. The precise distributor/version documentation for the recovered MDT file,
   beyond its sparse FERRET metadata and the established numerical link.

No new Maximenko download is needed to reproduce the supplied velocities.
If the stress means used a different period/product, that original monthly
source—not an arbitrary replacement—is still required. Extending circulation
into the existing northern/southern polar and internal unsupported ocean cells
will require a separately justified source with adequate coverage or a reviewed
boundary treatment. No specific replacement dataset is assumed here.

The next milestone should remain **offline circulation preparation**: resolve
the stress mean history, agree a target mean period and sign convention, choose
and document missing-coast/open-boundary treatment, and validate face transports
and coverage on the unchanged native ERA5 grid. Use the recovered MDT velocity
as a traceable comparison, the tested variable-f spherical Ekman operator, and
shared finite-volume faces with explicit budgets. Validate resolution/magnitude
sensitivity and the assumption that a surface mean current represents transport
through fixed late-winter H before proposing SST advection or vertical export.
A conservative calculation and a reproducible input are necessary, but neither
alone establishes a physically suitable full-domain circulation field.
