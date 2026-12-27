# V04-P — ECCO fixed-layer heat-budget feasibility

**CONDITIONAL GO — establish authenticated Earthdata access to the frozen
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
