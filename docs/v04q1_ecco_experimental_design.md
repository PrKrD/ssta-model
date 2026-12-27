# V04-Q1 | Regional anomalous heat budget • 27 December 2026

**Question.** On the same spatial and temporal support, does the model lack
reinforcing ocean increments (H1), remove too much variance (H2), or show
mixed source, sink, forcing and structural discrepancies (H3)? First test
whether the regional deficit itself survives matching. A null or ambiguous
result is admissible. ECCO is a constrained model, shares observational
information including altimetry and hydrography, and may itself miss variance.
This is a preregistration, not a multiyear result or acquisition authorization.

## Evidence that limits interpretation

The authors' abstracts ([Buckley et al. 2014](https://doi.org/10.1175/JCLI-D-13-00316.1)
and [Siqueira et al. 2024](https://doi.org/10.1175/JCLI-D-23-0686.1), accessed
via Crossref) motivate different cautions. The former integrated to maximum
climatological mixed-layer depth, grouped Ekman and air–sea forcing, and
found important subpolar diffusion and bolus effects in an earlier estimate.
The latter found greater extratropical variance and ocean influence in
eddy-resolving simulations relative to coarser counterparts and highlighted
ECCO differences. Neither supplies our H, partition, lag tests or expected sign.

Repository constraints (corresponding V04 reports in this directory):

* B: prescribed incoming anomalies raised deep variance but worsened persistence.
  G/G2: large observed residuals and mean-advection sensitivity survive; operator
  errors and omitted-term arithmetic preclude reading a residual as a source.
* H/H2: relative shear and coeval surface differences do not disprove the
  first-order surface proxy or validate absolute currents. I/I2: adding paired
  anomalous geostrophy worsened residuals; native reconstruction did not
  explain away oversized heating. No rescaling, DUACS replay or integration.
* J: full flux without extra damping overshot shallow variance and degraded
  structure. J2: changing gamma changes memory and the boundary reservoir too;
  K retained the reference. Amplitude alone is not adequacy.
* L: initialization matters early but does not explain the persistent gap.
  M/N: linked depth interpolation sensitivity widened the deep gap. O:
  discrete exchange pairing passes, not absolute rates; incoming temperature
  strongly affects apparent loss. Do not equate this box with rapid sites.
* [P](v04p_ecco_feasibility.md) demonstrated a February 2008 ledger, not
  attribution. Its physical-cut storage shift (+2.49 W/m² regional) and
  staircase spread require separate cut checks.

## Window and local inventory

Paths below runs/scientific_analysis unless noted. Availability is not a
claim that every cell passes the eventual joint mask.

| Candidate | Retained evidence and limitation |
|---|---|
| **A: February 2008–January 2013** | Primary, selected for complete actual increments. v04b_prescribed_subsurface/{B0,control}/north: all 60 monthly states.nc and tendencies.nc pairs per arm present; zero 1 Feb 2008 plus 60 completed endpoints through 1 Feb 2013. Use final states, not all half steps (control saves endpoints). Control retains forcing, damping and diffusion; no paired transport. It also supplies boundary states, so differences include response interactions. |
| B: January 2004–December 2017 | 168 monthly labels within Argo and L, not B0. v04l_long_historical_reference/analysis/{L0,L_control}_common.nc each retain 480 endpoints × 22,052 cells, 1 Feb 1979–1 Jan 2019; L0 also has applied atmospheric and Ekman tendencies for 479 months through Dec 2018. Use indices 349–408 for A, 348 as developed start. Long state/forcing context possible; native process reconstruction stopped: [M03](m03_external_scientific_archival.md) archived 3,832 L state/tendency files, not these compact products. No restore. ECCO means feasible by catalogue, closed intervals only through Nov 2017 (167). |
| C: 1992–2017 | All four monthly collections have 312 labels; both first-of-month snapshot families cover Feb 1992–Dec 2017 (311 boundaries, 310 complete intervals). No early Argo; internal seasonal context only, not a common baseline. No B/C acquisition proposed. |

**Dated correction to P:** first-of-month CMR name sets and exact-time
queries (zero hits at 1992-01-01 and 2018-01-01 for both snapshot families)
supersede the assumed final boundary. Do not impute January 2018 or
substitute a monthly mean. Calendar coverage is not payload verification.

Local data/processed/argo_fixed_layer/potential_temperature/argo_fixed_layer_potential_temperature.nc
has 180 monthly estimates Jan 2004–Dec 2018 (1°, theta_candidate, joint_support,
H_effective and bounds). Use the original fixed-layer operator, not SST.
Annual24 is already applied in B0/control (separate K/day fields) and
preserved on L support; do not reconstruct from PCs, substitute raw radiation
or access historical external paths. M03 also archived daily DUACS and raw
radiation. No dependency on these or retired resources.

Freeze P's 48–56°N, 45–30°W native centre selection, original bilinear
time-fixed winter H mapped by wet-area quadrature, complete coverage,
positive wet thickness and cut above bottom (195 qualified in pilot).
Keep full native closure first. For comparison intersect polygons with
original supported Argo footprints and E3; use fixed complete-time wet
overlaps, no gap filling. Report retained area/count, H differences,
partial coverage, and repeat on complete footprints only. Use original
model observation weights for B/L, normalize ECCO overlap by represented
volume for temperature, area for areal heat, freeze weights at reference
geometry and apply identical linear maps to every increment and state.
If footprints cannot be matched, stop local claims; never compare different
masks as paired. Report native vs coarsened variability separately.
Use completed endpoint labels for B/L/ECCO; compare Argo monthly means
primarily with ECCO monthly thickness-weighted THETA and B0 time-integrated
state means (trapezoid actual saved times including previous endpoint).
Also report endpoint proxy against means as in historical evaluation;
control/L endpoints are not means. Never close storage with monthly means.

## Discrete specification (proposed)

Per native column let A=rA, d=drF hFacC, f the P reference fraction
clip((H−z_top)/drF,0,1) with positive-down interface depths, s=1+ETAN/Depth,
h=Σfd s, C=ρcp Σfd s THETA (J/m²), T=C/(ρcp h) (°C), ρcp=1029×3994
in SI per P. Endpoint differences use UTC Gregorian seconds τ (including
29 February); overbars with subscript mid denote arithmetic endpoint means.
Anomalies in T are K. Positive flux warms, volume convergence adds water.

* For each ADV and DF family use Σf(W−E+S−N)/A and
  Σf(bottom−top)/A for upward vertical flux, multiplying native °C m³/s
  by ρcp. ADVx/y/r_TH give combined residual advection; DFxE/yE_TH
  and DFrE_TH + DFrI_TH give lateral and vertical diffusion. Keep top,
  effective lower flux (weighted adjacent interfaces), exposed lateral
  steps and external boundaries explicit; cancel shared equal weights only.
* Surface Q = TFLUX−oceQsw plus Σf oceQsw (p_top−p_bottom),
  p(z)=0.62 exp(−z/0.6)+0.38 exp(−z/20), metres, P truncation from first
  centre below 200 m. TFLUX includes mass heat. No second shortwave,
  freshwater heat or geothermal term. R=ΔC/τ−ΣQ_i includes all unmatched
  terms; retain signed, RMS and maximum before adding R.
* Check Δh/τ independently with same convergence on UVELMASS dyG drF,
  VVELMASS dxG drF and WVELMASS A, no second wet factor. −W_top is
  already counted; oceFWflx absent, not a separate observed closure.
  Repeat shallow/deep P stairs. Physical z* sensitivity recomputes endpoint
  fractions with transformed interfaces at fixed depth below surface;
  report storage difference only, not an invented midcell transport.
* For **each** X=C,T,h use one A calendar reference per dataset and cell:
  b_m(X) is equal mean of five completed endpoints in boundary month m;
  apply cyclically also to initial state. Monthly means use forcing month
  instead. X'=X−b. Never reinitialize production or detrend independently.
  For C take increments I_i=τQ_i including R; for T take
  I_i=τQ_i/(ρcp h_mid) and I_vol=−T_mid Δh/h_mid, exact by
  Δ(hT)=h_mid ΔT+T_mid Δh. For h use volume increments and residual.
  For B multiply actual K/day by τ/86400, retain numerical remainder;
  C_B=1025×3990 H T_B, Δh=0. Check net against components, not another source.
* In each forcing month m set q_i=Σ I_i/Στ across years. Use
  J_i=I_i−τq_i and **J_cal=τΣq_i−[b_end(X)−b_start(X)]**.
  Then ΣJ_i+J_cal=ΔX' exactly, even across leap years and unequal endpoint
  samples. Report correction separately in all diagnostics. Heat flux
  anomalies are J_i/τ; do not divide anomalous heat by moving depth to
  infer anomalous T. Repeat with equal-month increment centering and
  corresponding correction. Removing year one requires refitting all baselines.

For x=T', increments J including corrections, Δ(x²/2)=Σ x_mid J_i
(K²; divide by τ for K²/s). For sample-centred variance use x minus the
same fixed sample mean at both ends. This is a change budget, not the
level of variance. Also report Var(Δx)=Σ_iΣ_j Cov(J_i,J_j), population
1/N, and Cov(J_i,Δx) row sums; compensating off-diagonals matter.
Compute after spatial averaging as well as area-average of local diagnostics
(regional cancellation is not local dissipation).

## Correspondence and exclusions

| ECCO → production | Class | Treatment |
|---|---|---|
| Gregorian intervals → actual solver intervals | Directly comparable | Match bounds, not record indices. |
| THETA/heat → anomaly state | Comparable after transformation | Common seasonal projection, H, units, sampling and footprint checks above; native LLC90 vs 0.5° solver. |
| Residual lateral + lower ADV → prescribed CNES/E3 mean and applied horizontal plus exchange | Partially comparable | Compare paired sums first; anomaly of absolute flux is not mean transport of anomalies. |
| Wind-driven transport → anomalous Ekman heating and any mean Ekman transport in E3 | Unidentifiable from available diagnostics | No separate ECCO Ekman convergence. Group model Ekman heating with ocean once, never with turbulent flux too. |
| Geostrophic and ageostrophic partitions → prescribed geostrophic transport | Unidentifiable from available diagnostics | No exact momentum split or independent absolute velocity validation. |
| Vertical ADV → paired obduction/subduction | Partially comparable | For outward volume D, model adds max(D,0) T_base−max(−D,0) T_cell before volume division; incoming anomaly zero. ECCO carries actual thermal structure, not this switch. |
| Resolved transients and GM bolus → no explicit evolving eddy source | Structurally unmatched | Embedded in ADV, no additive eddy estimate; GM streamfunction alone insufficient. |
| Lateral DF → horizontal diffusion | Partially comparable | Tensor/parameterized mixing vs constant 1000 m²/s; compare signed redistribution. |
| Vertical DF → no explicit counterpart | Structurally unmatched | Not paired exchange or an inferred gamma. |
| Deposited surface heat → Annual24 turbulent plus explicit damping | Partially comparable | Compare net first; radiation, ice and mass conventions differ. No exact split into external forcing and feedback (model gamma 16.072239642825945 W/m²/K). |
| Moving volume/freshwater → fixed H | Structurally unmatched | Keep conversion and mass ledger separately. |
| Residual → numerical remainder | Partially comparable | Audit only; no physical attribution. |

Formally for the same face operator, seasonal anomaly of uT comprises
ūT' + u'T̄ + (u'T'−mean_m(u'T')); convergence includes divergence times
temperature as well as gradient terms. Monthly scaled velocities and tracer
means lack submonthly covariance, reconstructed face states and exact bolus
partition. Stop exact decomposition; no product-of-means substitution.
Compare total ocean (ADV+DF vs horizontal+exchange+diffusion+Ekman),
surface and unmatched corrections. Do not sum parent and child terms.

## Locked analysis and gates

1. Require unique ordered bounds, matching geometry/units, finite wet data,
   seam antisymmetry, all months and reproduction of P ledger to reported
   precision. Proposed screening gates for each cut/month: raw spatial RMS
   below 0.001 W/m² and 1e−10 m/s (order-of-magnitude headroom over P;
   engineering checks, not physical error bars). Investigate failures before
   pooling. Require heat, increment and half-square identities including
   remainders within 1e−10 times max(1, sum absolute operands) in stated SI
   units using float64. Report residual and calendar shares; withhold
   attribution when they can reverse a contrast.
2. Primary: matched local temporal variance gaps (Argo−B0, ECCO−B0),
   regional series variance, process RMS rates and increments, signed mean
   midpoint products split into positive reinforcement and negative loss,
   and compensation matrix. Report start-state Cov(x_start,J_i) and
   Var(J_i)/2 separately (midpoint includes self-injection). Compare
   B0−control and L0−L_control responses, not causal process deletions.
3. H1-compatible if ECCO shows more positive ocean reinforcement alongside
   larger variance; H2-compatible if B0 shows larger negative work at
   comparable state amplitude (also normalize by mean squared midpoint,
   omit zero denominator). H3-compatible if both, or surface/structural
   contrasts materially offset ocean differences. Do not rank mechanisms
   if signs depend on cut, sampling, initial year, control or uncertain
   support. Net covariance can be near zero in stationary energetic systems.
4. Report lag-1/3/6/12 persistence and both directions of state–increment
   covariance with matched pairs, seasonal DJF/MAM/JJA/SON summaries and
   five Feb–Jan annual means. Compare surface–ocean covariance and lagged
   state response: common atmospheric drivers, persistence and passive
   response can mimic feedback. Neither lag nor instantaneous sign identifies
   forcing versus damping without independent innovations or interventions.
5. Jointly resample all cells/products in aligned Feb–Jan blocks (one and
   two years, circular starts, truncate to five years; enumerate ordered
   draws, recompute climatologies from intact interval pairs, never difference
   across joins). For lags resample intact lag pairs by origin year. Show
   central 95% descriptive ranges, leave-one-year-out and first-year omission,
   not calibrated significance. Report pair counts and approximate effective
   N=N/(1+2Σρ_x(k)ρ_y(k)) through lag 12 for correlations, capped at N,
   flag unstable denominators. Only five seasonal replicates, fewer independent
   years; no primary spectra, coherence, decadal or interdecadal inference.
   Require consistent sign across block ranges and sensitivities for even
   directional support; otherwise report inconclusive. Longer context cannot
   manufacture independent A samples.

## Acquisition and resources

[Inventory](v04q1_inventory.json) freezes PO.DAAC links, exact CMR IDs,
revisions, .nc sizes, checksums and protected URLs. pilot_variables are
observed schema, not promises. Regenerate to a **new** file under runs/
with `PYTHONPATH=src .venv/bin/python experiments/plan_v04q1.py` (stdout;
public [CMR UMM-G](https://cmr.earthdata.nasa.gov/search/granules.umm_json),
short_name, page size 500, snapshot name pattern). Review differences;
never silently refresh. All seven families required for this design:
geometry once, THETA and ETAN snapshots each 61, monthly temperature
flux, surface heat, volume flux and mean THETA each 60. Mean THETA is
needed for mean matching, volume for independent audit, neither for raw
heat closure alone. SALT, corrected SSH, standalone freshwater, bolus
and wind diagnostics not requested. P's nine SHA-256 identities rechecked,
including geometry without CMR checksum; eight available SHA-512s matched.
All new entries carry SHA-512. Recheck size, digest, coordinates, actual
variables and time bounds before use; stop on mismatch or revision drift.

Measured free space 205 GiB; Q1 metadata only, no science transfer.
363 objects total 8,613,361,775 bytes; reuse 174,931,367, leaving
354 transfers. Below are **planning estimates**, decimal GB, incremental
over existing inputs. Allow 0.25 GB for compact evidence (195×50×60×
~30 float64 samples ≈140 MB plus indices, ledgers and masks), one worker.
P took 3.59 s; 60 repeats ≈216 s compute proxy, not a benchmark of Q2.
At illustrative 10 MB/s add 844 s plus authentication, latency, retries
and validation. Budget 1–2 GB RAM for decoded full arrays and temporaries
(50×13×90² doubles ≈42 MB per field); measure first, stream variables.

| Strategy | Transfer | Peak disk / retained | RAM and time estimate |
|---|---:|---:|---|
| Full files, sequential processing | 8.438 GB | 8.69 / 8.69 GB | 1–2 GB; ~18 min plus overhead |
| Sequential verified extraction, one file at a time | same | 0.315 / 0.25 GB **only if retirement authorized**; otherwise as full | same plus extraction/checks |
| Earthdata OPeNDAP native index projection | ~0.1–0.3 GB **if** tight slabs, not verified | ~0.55 / 0.25 GB if streamed into retained subsets | ~0.5 GB projected; 10–30 s network at same rate plus hundreds of requests and processing, allow full compute time |

CMR UMM-C links [OPeNDAP](https://opendap.earthdata.nasa.gov) for both
snapshots and 3D temperature flux. This is not proof of end-to-end
subsetting. Test variable and tile/j/i hyperslabs against pilot bytes
(decoded values and masks) only after authorization; no geographic crop,
interpolation or assumed service rotation. Preserve all levels, metrics,
corner bounds, neighbouring staggered faces and shared IDs; tile 10 j=89
north uses tile 2 U(j=89−i,i=0). Keep global geometry locally. Subset
checksums cannot verify whole files. Stop subset route until all families
and equivalence pass. No automatic raw retirement: [policy](scientific_data_retention_policy.md)
requires verified recovery, exact paths, separate approval and executed ledger.

**Smallest verified route:** acquire only missing A files serially, retain
originals under data/raw/ecco without overwrite, extract immediately into
runs/scientific_analysis/v04q2/{regional,ledgers,receipts}; reuse endpoints.
Hash before atomic installation, journal source/version, mask, indices,
software and output hashes for restart. No speculative B/C, no automatic
cleanup. Use NASA Earthdata Login and PO.DAAC application consent in browser,
OS credential store or private user-only netrc outside repository, trusted
hosts only; never log tokens, redirects, cookies or headers. Public catalogue
access does not establish protected access (P used manual files after 401).

**CONDITIONAL GO —** User action: establish Earthdata access outside the
project and separately authorize Q2 and its ~8.69 GB retention. First verify
one missing March 2008 temperature-flux file against the manifest; only
then complete A, reconstruct three cuts and apply the gates above. No Q2
activity, new integration, parameter change or restoration in Q1.
