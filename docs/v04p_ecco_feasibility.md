# V04-P — ECCO fixed-layer heat-budget feasibility

**GO — the supplied files support a regional model-assisted heat-budget benchmark.**
The February 2008 pilot is complete; see the dated numerical closeout below.

**Historical metadata-only decision (superseded): CONDITIONAL GO — establish authenticated Earthdata access to the frozen
nine-granule V4r4 package.** Published native diagnostics and both storage
endpoints are available in the catalogue, and the package fits the resource
limits. The payload probe returned HTTP 401. No ECCO science data were
downloaded, no H remapping was executed, and no budget closure, model agreement
or missing-process result is claimed.

## Scientific target and preservation

[Buckley et al. (2014)](https://doi.org/10.1175/JCLI-D-13-00316.1) integrated
the budget to the maximum climatological mixed-layer depth. That motivates
testing a comparable fixed-depth budget, not copying their depth field or
assuming their results transfer to this release or model. The latest accepted
production reference remains original bilinear, geographically varying,
time-independent winter H, CNES/E3 paired face transport, Annual24 forcing,
zero incoming subsurface anomaly, and unchanged surface damping/diffusion
(16.072239642825945 W m⁻² K⁻¹ and 1,000 m²/s). The accepted B0 method remains
half-day CN/ABA and MUSCL-MC/SSPRK2. Starting local and remote main were
a5542d4f8df973b44e0551aa16fefc09ebc08d37; existing local V04-O1 changes were
not part of this publication.

V04-L's initialization result and V04-M/N's depth sensitivity did not resolve
the deep variance deficit. V04-O verified the discrete pairing but did not
validate its absolute rate; the zero base anomaly matters to thermal exchange.
V04-O1 found no relevant Oleander overlap. ECCO can test accounting and
model-assisted structural hypotheses, not substitute for independent velocity
profiles. ECCO assimilates or is constrained by related altimetry and Argo
sources. LLC90 also cannot generally resolve mesoscale transports or local
rapid-obduction tails in the same way as the existing 0.5° solver.

## Dataset inventory

[PO.DAAC's release description](https://podaac.jpl.nasa.gov/announcements/2021-04-27-ECCO-Version-4-Datasets-Release)
and the [V4r4 guide](https://ecco-group.org/user-guide-v4r4.htm) describe native
LLC90: 13 tiles of 90 × 90, 50 vertical levels with variable spacing, nominally
1° at the equator and nonuniform physical resolution. Tracer centers and
face-normal transports are staggered on an Arakawa C grid. Tiles need native
connections, signs and rotations; i and j are not necessarily east and north.
The time-varying series spans 1992–2017, with the final boundary at
1 January 2018; the selected interval fits the B0 window. The separate
0.5° interpolated products are not a conservative closure substitute.

The [machine-readable inventory and manifest](v04p_ecco_acquisition_manifest.json)
contains exact PO.DAAC collection short names, links, variables, granule names,
URLs and object sizes. The availability distinctions are:

| Role | Direct diagnostics | Use / limitation |
|---|---|---|
| Ocean temperature | Native monthly mean THETA, °C | Model potential temperature; SALT comes in the same granule but is not needed for this temperature budget. Monthly mean THETA is not endpoint storage. |
| Geometry | XC/YC, XG/YG and corner bounds; rA (m²), dxG/dyG and drF (m), Zp1, Depth, dimensionless hFacC/W/S | Compute wet thickness and native face metrics. Use LLC topology, not a geographical finite difference on tile arrays. |
| Volume transport | Monthly UVELMASS, VVELMASS and WVELMASS (velocity-like, m/s); oceFWflx (kg m⁻² s⁻¹) | Multiply by dyG·drF, dxG·drF and rA respectively to obtain m³/s. Do not apply a second hFac or moving-thickness factor to the scaled velocities. Freshwater mass exchange matters to the volume/reference ledger. |
| Advective temperature transport | Monthly ADVx_TH, ADVy_TH, ADVr_TH (°C m³/s) | Native face-integrated residual advection, including GM bolus effect in the heat-budget convention. Do not multiply mean velocity by mean temperature: unresolved time covariance and face/transport details would be lost. |
| Diffusive transport | DFxE_TH, DFyE_TH, DFrE_TH and DFrI_TH (°C m³/s) | Native explicit lateral and explicit/implicit vertical terms. Archive diagnostics do not separately identify pure Redi, pure GM heat flux and resolved heat advection. The [optional GM streamfunction](https://podaac.jpl.nasa.gov/dataset/ECCO_L4_OCEAN_BOLUS_STREAMFUNCTION_LLC0090GRID_MONTHLY_V4R4) describes bolus volume circulation, not its archived monthly temperature-flux covariance. It was not included or acquired. |
| Forcing | Monthly ocean TFLUX and oceQsw, W/m² | Follow the [native heat-budget tutorial](https://ecco-v4-python-tutorial.readthedocs.io/ECCO_v4_Heat_budget_closure.html): account for the vertical penetrative shortwave deposition and avoid counting it twice. TFLUX already accounts for mass-flux heat; it is not simply a turbulent air-sea anomaly. Geothermal forcing is ancillary, not in these standard heat granules; exclude columns whose represented volume touches the seabed for this pilot. |
| Storage | THETA and model ETAN snapshots at both monthly boundaries | Construct heat content with the tutorial's nonlinear free-surface scaling; use ETAN, not corrected dynamic SSH. Include exact interval seconds and native wet volume. This tendency is derived, not a separate supplied fixed-H monthly diagnostic. |

## Fixed-layer control volume and proposed checks

Preselected without inspecting any ECCO field: **48–56°N, 45–30°W** subpolar
interior box, **February 2008**, endpoints 1 February and 1 March at 00:00 UTC
(29 days). Geographic selection labels native cells; all flux differences
require their neighboring faces and, if crossed, tile topology. Report actual
wet/common support, with no silent extrapolation at source coastlines or
invention of H across gaps. Remap the accepted native winter H by wet-area
overlap to ECCO tracer footprints and quantify mask mismatch and unresolved
subcell H variability. Do not remap transports to latitude–longitude before
forming native divergence. Volume-average THETA over wet thickness inside H;
choose ocean columns with valid masked support and an interface above the
seafloor. Aggregate across the same common region before comparing to B0.

For an exact **discrete** ledger, first use each mapped H's bounding native
interfaces as two fixed staircase controls. Sum cell storage and signed
native flux convergence with the same mask; include both the lower horizontal
surface and lateral faces exposed where neighboring columns have different
depths, each face once, including tile seams. This closes a grid-aligned
volume, not the exact physical mapped-H cut. To compare closer to H, use
fractional weights on the cut cells (clipped to wet thickness); the weighted
sum of the full-cell tendency equation has an algebraic closure, but
interpreting the weighted fluxes as flux through the actual sloping lower
boundary assumes unresolved within-cell structure. Use staircase brackets to
measure sensitivity, not to fabricate an exact midcell face diagnostic.
Never infer physical lower-interface exchange from vertical velocity alone.

For reference-coordinate weights, the storage calculation is proportional to
rA × drF × hFacC × THETA × (1 + ETAN/Depth) at each endpoint, as in the
tutorial. A constant *physical* depth cut in z* can move relative to the
coordinate cells as ETAN changes: if using timestamp-dependent weights, retain
the mask-change/storage contribution and do not claim closure from fixed
weights alone. Distinguish the fixed reference-coordinate approximation from
a strictly fixed physical H, quantify the difference, and stop if it
dominates the proposed comparison. Report both signed volume and temperature
balances and reference-temperature sensitivity. Convert ECCO terms using
ECCO's documented density/heat capacity (1029 kg/m³, 3994 J/kg/K in the
tutorial) before any comparison with the project's conventions. Compare
like fluxes and source/storage units, and apply any temperature-reference
shift consistently to storage, transport and freshwater terms. A single
month cannot define a common calendar climatology or support a low-frequency
anomaly or skill claim.

## Resources and decision record

NASA CMR gives **174,931,367 bytes** for nine compressed native objects,
including 64,300,943 bytes for the temperature-flux month, 30,614,531 for
volume flux and 8,572,887 for geometry. These are one month's means (not a
multiyear/global workup) plus four necessary boundary snapshot objects, not a
claim that a geographical filter subsets the download. A native float32
3D field is about 21.1 MB decoded; slice by field/tile and retain only compact
regional diagnostics. The planned compressed package plus 100 MB scratch
would be below 500 MB incremental disk and the 250 MB download cap. Starting
main-drive availability was approximately 220.8 GB. The 2 GB reserve was
not approached. No large ancillary archive, extra month or alternative model
release was requested.

CMR metadata succeeded. A capped single-byte GET against the advertised
PO.DAAC object reached **HTTP 401**, transferring **zero science bytes**;
no Earthdata token or netrc login was configured. The numerical pilot
therefore did not run. Authenticated access to the exact package is the
single outstanding practical requirement. The closure and geometry checks
above are unexecuted acceptance checks, not assurances that ECCO will meet
them. No model states advanced, production inputs changed, archive bytes
were restored, or follow-on investigation initiated.

## 27 December 2026 — numerical closeout

The nine user-supplied inputs were found under the repository's raw ECCO
directory, not the operating-system root. All nine lengths matched the CMR
manifest (174,931,367 bytes); all passed the NetCDF4 header/open/schema
checks. Their actual paths, SHA-256, dimensions and units are in the updated
manifest. Monthly bounds and both snapshot times align exactly over 29 days.
The monthly volume file supplies WVELMASS at the upper face but **does not**
contain the catalogued oceFWflx. The calculation uses the supplied top
vertical volume flux directly (upward is out of the ocean); it does not
infer a surface term by closing the residual. Over this box, downward top
volume flux averages 1.386 × 10⁻⁸ m/s. An independent freshwater comparison
was not performed. No additional science bytes were downloaded.

The frozen box contains **195** native wet cells (area **8.898 × 10¹¹ m²**);
all qualify under this support screen, including **13** tile-10 upper-edge
cells requiring the rotated tile-2 neighbor. The algorithm sums original
staggered volume and heat face convergences; the same signed seam flux
enters one cell and leaves the other. Horizontal convergence includes the
exposed lateral step faces where neighboring H differs, not merely the
outer rectangle. All tested cuts end above the bottom wet cell, so no
geothermal forcing correction was inserted. Native H was remapped by
area-weighting bilinear quadrature points inside each ECCO quadrilateral;
each point uses the original containing wet model cell. Doubling quadrature
from 8 × 8 to 16 × 16 changed H by **0.667 m area-RMS**. This measures
quadrature sensitivity, not unresolved depth variability or exact spherical
polygon overlap. B0 terms were sampled and averaged using the same box
quadrature and common support.

### Native closure and cut sensitivity

Positive W/m² heats the represented layer. The fluxes below are integrated
over the selected levels and divided by physical horizontal area.

| Area-mean term (W/m²) | Shallower interfaces | Fractional reference-depth cut | Deeper interfaces |
|---|---:|---:|---:|
| Heat storage | −133.938 | −138.731 | −141.766 |
| Horizontal advection | +66.039 | +55.119 | +44.723 |
| Lower-interface advective convergence | −56.064 | −44.372 | −33.605 |
| Lateral diffusion | −0.798 | −1.238 | −1.681 |
| Explicit vertical diffusion | +93.339 | +73.468 | +58.968 |
| Implicit vertical diffusion | −74.378 | −59.636 | −48.101 |
| Surface term excluding shortwave | −218.279 | −218.279 | −218.279 |
| Shortwave absorbed inside layer | +56.203 | +56.207 | +56.209 |

Fractional-layer mean potential temperature is **7.443 °C**, versus
**7.484/7.400 °C** at the shallow/deep interfaces; the represented reference
volumes are **1.676/1.785/1.909 × 10¹⁴ m³** (shallow/fractional/deep).
Shortwave is removed from TFLUX and redistributed using the ECCO optical
scheme, not counted again at the surface. The fractional cut's signed mean
heat residual is **+1.11 × 10⁻⁶ W/m²**, with per-column area-weighted RMS
**4.72 × 10⁻⁵ W/m²**. The corresponding volume residual is **+7.95 × 10⁻¹⁴
m/s**, RMS **2.45 × 10⁻¹² m/s**. Both staircase variants give similarly
small residuals. The fractional inventory is a fixed weighted sum of
native conservative cells, **not** an independently closed budget at the
actual sloping geometric interface. Allowing the cut weights to follow
an exact fixed geometric depth at the two moving z* snapshots changes
storage by **+2.49 W/m²** on average (**2.58 W/m² RMS**); there is no
corresponding resolved time-mean cut-face flux in this package. Changing
the staircase changes separate advection terms by over 20 W/m² while
compensating in their sum. Report native total budget and interface
sensitivity together, not a component-by-component physical attribution
from one chosen discretisation.

B0 on this common box has final **−0.0520 K anomaly**, and area-aggregated
heat-equivalent terms of **−16.33 W/m² atmospheric**, **−2.64 Ekman
heating**, **+0.44 surface damping**, **+0.82 horizontal advection**,
**+0.87 paired exchange** and **+0.08 horizontal diffusion**, net
**−16.75 W/m²**. This establishes workable common regional aggregation,
not agreement: B0 is a zero-start anomaly driven by narrower forcing,
whereas ECCO's numbers are absolute February storage/transport, with
residual-mean advection and different mixing and boundary terms. No
common ECCO climatology is inferred from this month. The remap and the
native-face budget can support a subsequent regional comparison with
consistent anomalies; rapid-obduction cell-scale validation cannot be
inferred.

[Numerical ledger](../runs/scientific_analysis/v04p_ecco_feasibility/numerical_result.json)
and [budget figure](../runs/scientific_analysis/v04p_ecco_feasibility/budget_sensitivity.pdf).
The pilot took about **3.59 s** internally and the run evidence occupied
under **1 MB allocated** at figure closeout, excluding original inputs.
Free capacity remained above 220 GB. The initial source-domain guard was
corrected for the nonuniform polar row spacing; a failed serialization
caught dry NaNs outside sampled levels and was preserved. The final masks
ignore them only at zero weight, with finite budget checks on qualified
support. No production config or input was changed.

**Definitive recommendation: GO for a subsequent regional ECCO
heat-budget investigation**, with conservative native ledgers, a common
anomaly reference and explicit cut-depth sensitivity. The demonstrated
regional closure is sufficient; it does not establish a correct missing
process or independent validation. No subsequent investigation is started.
