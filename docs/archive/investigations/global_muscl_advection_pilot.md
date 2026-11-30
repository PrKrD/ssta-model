# Global-grid, partial-coverage MUSCL pilot

> History reset (2026-11-29): this report preserves the original experiment and
> measurements. Old default-viewer, retained-output and protection statements
> describe that earlier milestone. Generated runs are now retired; important
> evidence is [archived](../experiment_evidence/README.md). See the
> [Static viewer and reproduction prerequisites](../../experiment_reset_and_static_viewer.md).

## Scope and interpretation

This experiment adds only horizontal temperature advection to the existing
global-grid extratropical SST anomaly model for **January 1979–December 1980**.
The original active SST domain remains **506,881 cells**. MUSCL is applied to
**313,474 cells**, covering **175,319,406.57 km²**, or **76.8247% of active area**
(61.8437% of active cell count). Other cells continue with the original
surface forcing, damping and diffusion. Diffusion still couples supported and
unsupported circulation regions wherever the original diffusion geometry allows.

This is a **global-grid, partially advected hindcast with prescribed exterior
anomalies**, not a complete global circulation integration. The parent domain
includes the original northern and southern extratropics outside inclusive
±20°; tropical cells have not been added. No subduction/obduction exchange,
lambda_obd, evolving H or subsurface memory is used. The full historical record
has not been run, and no current viewer/API assets were replaced.

The matched control reproduces all 23 saved baseline integrated frames
**bitwise in float32 in both hemispheres**, including masks and calendar labels.
Both observed January initial fields also remain unchanged. This directly
checks recovery of the established global physical model when advection is off.

All three cases completed and numerical checks passed. On the core, adding
advection changes SST by **0.16897 K RMS**, while reversing the monthly split
changes it by **0.03143 K RMS**. ERA5 RMSE worsens from **0.53713 to 0.55647 K**.
These results support a functioning experimental implementation, not proceeding
automatically to a full historical run. Splitting and prescribed-boundary
uncertainties require review first.

## Architecture and optional configuration

The implementation follows the existing array-physics / core-orchestration /
offline-analysis separation:

- [masked_advection.py](../../../src/ssta_model/physics/masked_advection.py) constructs
  supported spherical faces and a packed core topology. `MaskedMUSCL` reuses
  the existing [TransportGrid](../../../src/ssta_model/physics/advection.py) MC limiter,
  SSP-RK2 update, CFL subcycling, bounds checks and budget quadrature. Only the
  masked face/state access and tendency assembly are adapted. No alternative
  numerical scheme or implicit-advection matrix is introduced.
- [core/advection.py](../../../src/ssta_model/core/advection.py) validates circulation
  and saved baseline inputs, constructs static coverage, and supplies monthly
  inflow endpoints. It retains the necessary current/next baseline arrays,
  not a full time-space cube.
- [simulation.py](../../../src/ssta_model/core/simulation.py) inserts the optional
  transport stage before or after the **unchanged** monthly surface/diffusion
  call. The diffusion solver and its geometry, forcing reconstruction and
  input-validation modules are unchanged. No advection section means disabled;
  `[advection] enabled=false` also uses the original numerical path.
- [global_advection.py](../../../src/ssta_model/analysis/global_advection.py) creates
  three short experiment definitions from the existing baseline configuration
  and launches independent cases. [Diagnostics](../../../src/ssta_model/analysis/global_advection_diagnostics.py)
  read only completed monthly fields. The [tracked pilot definition](../../../configs/global_muscl_advection_pilot.toml)
  fixes the two-year period and source locations.

Enabled advection explicitly requires a split order, circulation product,
baseline directory and CFL ≤0.25. Configuration loading rejects periods other
than January 1979–December 1980 while this feature remains a pilot. It adds no
production/default control, frontend option or API parameter.

From the repository root, using the existing local datasets:

```sh
.venv/bin/python experiments/run_global_muscl_pilot.py
.venv/bin/python experiments/analyse_global_muscl_pilot.py
```

The first command refuses an existing output directory, including partial runs.
For another independent run, copy the small pilot definition and choose a new
ignored output location. The analysis command also refuses to overwrite its
completed diagnostic record. These commands never prepare circulation or refit
atmospheric products.

## Governing equation and numerical treatment

With fixed H and mean circulation,

\[
\partial_t\Theta'=
\frac{F-\gamma\Theta'}{\rho_0c_pH}
+\frac{\nabla_h\cdot(\kappa H\nabla_h\Theta')}{H}
-\left(\mathbf v_{geo}+\frac{\mathbf M_{Ek}}{H}\right)\cdot\nabla_h\Theta'.
\]

F is the same saved 12-PC historical turbulent regression forcing. Parameters
remain γ=16.072239642825945 W m⁻² K⁻¹, κ=1,000 m² s⁻¹,
ρ₀=1,025 kg m⁻³ and cₚ=3,990 J kg⁻¹ K⁻¹. H is the selected fixed bilinear
de Boyer Montégut maximum-monthly-climatology field. No forcing, coefficient or
mask is tuned to favour advection.

For volume \(V_i=H_iA_i\), outward face volume transport \(F_{if}\) and an
upwind reconstructed face state q,

\[
V_i\dot\Theta_i=-\sum_f F_{if}(q_f-\Theta_i)
=-\sum_f F_{if}q_f+\Theta_i\sum_f F_{if}.
\]

The second term is the discrete transport-divergence correction. It is formed
from these same faces, not from saved total subduction. Thus a spatially constant
anomaly has exactly zero advective tendency even for divergent transport.

Depth-integrated currents H(u_geo+u_Ek) and H(v_geo+v_Ek) are averaged between
adjacent centres. Eastward transport multiplies the meridional face length;
northward transport is negated to obtain southward-index transport and multiplies
the zonal face length at the latitude edge. Longitude wraps once at 0/360°,
with a single shared transport per face and no duplicate ±180° cell.
The inherited circulation radius is 6,371,000 m, while volumes use unchanged
model areas for radius 6,371,229 m. This small existing distinction is explicit;
the grid and model areas have not been changed.

MC-limited slopes use core neighbours on both sides of an axis. Where that
stencil crosses a core boundary or physical coast, the normal slope is zero,
giving the same justified first-order boundary fallback as the regional pilot.
Both forward-Euler stages and the accepted SSP-RK2 state are checked against the
initial/inflow envelope. Values are not clipped. The prior
[scheme comparison](advection_scheme_comparison.md) documents the method's
derivation, measured convergence and its limitations near extrema; a
one-dimensional TVD result is not treated as a multidimensional proof.

Advection steps satisfy
\(\Delta t\max_i\sum_f|F_{if}|/V_i\le0.25\).
The two original independent hemispheres choose steps from their own actual
supported geometry. Each month is divided into n equal pieces using a ceiling
so its Gregorian endpoint is reached exactly. No substep/stage is saved.

## Deterministic masks, coasts and source limits

The masks are built from H, both components of both currents, ERA5 ocean and
the unchanged active SST domain. Neither total subduction nor its mask is read.
Every disconnected fragment satisfying the same support rule is retained;
there is no skill-based region selection or arbitrary component-size cutoff.

1. **Vector support:** active parent cell, positive finite H and complete finite
   combined eastward/northward velocity.
2. **Known shared faces:** neighbouring supported ocean centres supply the
   averaged depth-integrated current. Only an actual ERA5 land neighbour permits
   the existing resolved-grid zero-normal-transport approximation. Missing or
   inactive ocean is not land and leaves the face unknown.
3. **Face/stencil eligibility:** a vector-supported cell has four known incident
   faces and hence the immediate velocity neighbours needed for the MC stencil,
   with the coastal first-order fallback. These two saved cell masks coincide
   for this regular-grid criterion; their meanings remain distinct.
4. **Actual core:** each ocean neighbour of an eligible cell must itself have
   an eligible face stencil. This extra deterministic erosion leaves a supported
   first exterior ocean ring and a second cardinal velocity-support ring.
   Unknown faces touching the final core cause a hard failure.
5. **Halo:** ocean cells in the first/second exterior cardinal rings are recorded
   separately. They supply fixed circulation and prescribed baseline temperature,
   not extra prognostic advection cells.
6. **Original-physics-only:** active parent minus core. These cells remain in the
   existing SST/diffusion solve and retain missing advection support.

The original source latitude limits, inactive tropical ocean and internal
open-ocean gaps therefore remove neighbouring core cells, rather than becoming
invented zero velocities or artificial walls. At exact polar cells advection
is absent; the original diffusion polar-cap treatment remains unchanged.

| Mask | North cells / area km² | South cells / area km² | Global area km² |
|---|---:|---:|---:|
| Parent SST domain | 232,211 / 88,678,728.81 | 274,670 / 139,528,335.90 | 228,207,064.71 |
| Complete vector | 113,346 / 63,843,211.56 | 218,269 / 121,156,382.24 | 184,999,593.80 |
| Face/stencil eligible | 107,836 / 60,916,221.68 | 213,787 / 118,768,933.44 | 179,685,155.12 |
| **Actual MUSCL core** | **103,570 / 58,641,901.57** | **209,904 / 116,677,505.00** | **175,319,406.57** |
| First exterior ocean ring | 4,094 / 2,178,841.25 | 3,831 / 2,063,142.19 | 4,241,983.44 |
| Second exterior ocean ring | 4,142 / 2,210,868.04 | 3,795 / 2,043,340.90 | 4,254,208.93 |
| Original-physics-only | 128,641 / 30,036,827.24 | 64,766 / 22,850,830.91 | 52,887,658.15 |
| Four-ring interior core | 89,031 / 51,003,435.95 | 194,451 / 108,353,271.77 | 159,356,707.72 |

The vector-to-face requirement loses 5,314,438.68 km²; the extra exterior support
requirement loses another 4,365,748.55 km². Together, 9,680,187.23 km², or **5.2325%
of vector-supported area**, is excluded from advection. These areas remain in
the original SST model. Halo masks overlap the excluded-area categories and
must not be added to them as additional lost area.

The core has 33 northern and two southern connected regions, joining periodic
longitude seam components correctly. The smallest retained components contain
one cell and can have only known zero coast faces; retaining eligibility does
not assert nonzero local advection. Of the original vector-support components,
34 northern fragments (218 cells; 117,878.86 km²) and 11 southern fragments
(25 cells; 13,088.39 km²) lose all eligible core cells. Other components can split
under erosion. No missing-face fragment is forced into the core.
Actual core latitude ranges are 20.5–77.0°N and 20.5–66.0°S, compared with
vector support reaching 20–77.5°N and 20–66.5°S. Core coverage is **66.1285%**
of northern active area and **83.6228%** of southern active area.

## Prescribed open inflow and unchanged global diffusion

For every nonzero face crossing core to exterior ocean, both centre positions
must be valid parent SST cells with known circulation. Inflow is the baseline
anomaly linearly interpolated between those two baseline centres to the face,
then between the two known monthly endpoint states. Outflow uses the interior
donor state, with its boundary-normal first-order reconstruction fallback.
Physical zero-flux coast faces do not require a fictitious land temperature.

The adapter checks exact grid coordinates, H, active masks, initial values,
physical configuration, PC/regression hashes, forcing labels and interval
bounds against the saved **no-advection full-domain baseline**. Monthly baseline
float32 values are promoted to float64; January uses the saved float64 original
initial field. Both endpoints must be finite on the parent support. The caller
cannot extrapolate beyond them. ERA5 after January is used only in diagnostics,
not as an unannounced inflow observation.

Outside-core SST continues evolving under the original global physical solve.
The prescribed baseline inflow deliberately does not use that simultaneously
evolving exterior state. This one-way baseline conditioning is an approximation:
diffusion can transmit changes across core edges, while the next advective
inflow still comes from the fixed baseline trajectory.

Unlike the small regional experiment, **global diffusion is not cut at the
advection mask boundary**. The original parent diffusion graph, land/tropical
no-flux boundaries, polar cap, coefficients, CG solver and tolerances are reused
unchanged. No Strang split or replacement diffusion integrator is introduced.

The predeclared well-supported interior removes four cardinal ocean-cell rings
from artificial circulation boundaries, preserving genuine coastlines. Ring
distance follows repeated ocean-mask erosion with cyclic longitude, not latitude
wrap, and is a grid-index diagnostic rather than kilometres or travel time.
It is a boundary-proximity comparison, not a guarantee of independence from
prescribed inflow over two years.

## Cases, calendar and temperature budgets

| Case | Monthly operators |
|---|---|
| A | Original surface/damping/implicit diffusion; advection disabled |
| B | Same surface/diffusion update, then subcycled MUSCL |
| C | Subcycled MUSCL, then the same surface/diffusion update |

The advection mask is frozen and identical in B and C. January 1979 is the
observed initialization at the February integration boundary; February is the
first integrated forcing month. There are 23 intervals totaling **700 days**,
including February 1980's 29 days, and 24 represented monthly states through
December 1980. December's endpoint is 1 January 1981. This is the existing
interval-end state convention, not newly calculated monthly means.

Per advection interval, the saved budget is

\[
\Delta\sum_{core}V\Theta
=-\int\sum_{open}F_{out}q\,dt
+\int\sum_{core}\Theta\,\mathrm{div}_{faces}F\,dt.
\]

The two terms use the same RK-stage quadrature as the temperature update.
Multiply K m³ by ρ₀cₚ for joules. Nondivergent closed special cases conserve
content; arbitrary divergent temperature advection must not be incorrectly
required to conserve HΘ. The whole-parent monthly budget separately includes
the original surface forcing and damping evaluated at the implicit D-stage
state; internal diffusion exchanges cancel globally, including the polar cap.
Both advection and coupled residuals are checked. Boundary transport and the
divergence correction are saved separately rather than assumed to cancel.

## Controlled tests and boundary subset

The existing analytic Gaussian/sharp-tracer, convergence, zero flow, variable-H,
calendar and numerical budget tests remain. New tests check packed versus
original rectangular MUSCL equivalence, variable volumes, divergent constant
fields, periodic seam transport, open inflow/outflow, known physical coast versus
missing ocean, source latitude limits, both hemisphere latitude orientations,
closed-domain conservation, NaN isolation, invalid boundary rejection, optional
configuration bounds and explicit disabled-run recovery.

Actual global geometry checks preserve a constant 1 K field **exactly** in both
hemispheres. Their normalized budget residuals are 6.2×10⁻¹⁶ north and
1.9×10⁻¹⁶ south. The B/C saved masks are identical. Every used nonzero face has
known transport and supported exterior temperature; every active output is
checked finite and every inactive output stays missing.

An alternative inflow prescription was tested on the supported 1,701-cell
51–56°S, 170.5–190.5°E subset, wholly inside the actual global core. The existing
regional runner was reused for only `C1` and `C_held_boundary`, January
1979–December 1980, with identical inputs and the same three-cell assessment
buffer. Holding the preceding monthly baseline inflow instead of interpolating
gives **0.013897 K RMS** on 1,125 assessment cells. Files and the input-hash check
are in [boundary_subset/](../experiment_evidence/runs/global_muscl_advection_pilot/boundary_subset).
This is a controlled regional boundary sensitivity with the previous regional
no-normal-diffusion boundary, not a fourth full global experiment or a measured
global boundary-error bound. The global core/interior comparison additionally
tests proximity under the actual uncut diffusion geometry.

## Results, costs and readiness

**All three cases completed.** There are no non-finite active outputs, no newly
activated cells, and no applied face with unknown transport. All bounds and
budget checks passed. The complete suite passed **152 tests**, Ruff passed and
all 80 Python files passed the formatter check. The existing FastAPI/httpx
deprecation warning is unrelated. The numerical kernel and original diffusion/
forcing source fingerprints match those captured when the workers started.

Metrics exclude the shared January initialization and use the same masks and
23 endpoint/observational-month labels for all cases. RMSE is the square root
of the equal-month mean of area-weighted squared error; spatial correlation is
the mean monthly area-weighted spatial correlation, not temporal correlation.
Every ERA5 comparison has the full declared mask available at every month:
506,881 parent cells, 313,474 core cells and 283,482 interior cells. Model spatial
variances are first calculated about each month's area-weighted mean, then
averaged over months. Model endpoint versus observed monthly-mean comparison
retains the original approximation; these are retrospective skill metrics.

| Common domain | A ERA5 RMSE K | B ERA5 RMSE K | C ERA5 RMSE K | B−A RMS K | C−B RMS K |
|---|---:|---:|---:|---:|---:|
| Entire parent | **0.55321** | 0.56763 | 0.56737 | 0.14845 | 0.02801 |
| Advected core | **0.53713** | 0.55647 | 0.55597 | 0.16897 | 0.03143 |
| Original-physics-only | 0.60345 | **0.60314** | 0.60362 | 0.02110 | 0.01056 |
| Four-ring interior core | **0.53922** | 0.56016 | 0.55953 | 0.17529 | 0.02883 |
| Northern core | **0.64009** | 0.64823 | 0.64943 | 0.13848 | 0.03745 |
| Southern core | **0.47707** | 0.50409 | 0.50247 | 0.18238 | 0.02791 |

| Domain / statistic | A | B | C | ERA5 reference |
|---|---:|---:|---:|---:|
| Parent mean spatial r against ERA5 | 0.44887 | 0.39872 | 0.39925 | — |
| Core mean spatial r against ERA5 | 0.46416 | 0.39927 | 0.40025 | — |
| Interior mean spatial r against ERA5 | 0.46139 | 0.39092 | 0.39238 | — |
| Parent mean spatial variance, K² | 0.08609 | 0.08130 | 0.07980 | 0.34320 |
| Core mean spatial variance, K² | 0.09355 | 0.08754 | 0.08571 | 0.33350 |
| Interior mean spatial variance, K² | 0.09426 | 0.08800 | 0.08619 | 0.33506 |

Adding this fixed circulation **does not improve the main ERA5 comparisons**.
Variance is already much lower than observed in the control, and globally falls
further with advection; however northern core variance increases from 0.07776
to 0.08569 K² while southern core variance falls from 0.09362 to 0.08183 K².
Transport, prescribed inflow, physical diffusion and forcing response all
contribute. Historical variance changes are not a direct measurement of numerical
diffusion. The controlled analytic benchmarks remain the basis for preferring
MUSCL to donor-cell schemes, rather than attempting to tune γ/κ to these skill
numbers.

The largest local B−A difference over all saved states is **2.78287 K**; the
largest C−B difference is **0.76206 K**. These maxima are not global RMS values.
The B−A mean shift is only +0.00153 K over the parent and +0.00195 K on the core,
so substantial regional pattern changes coexist with a small global mean change.
The maps show strong Southern Ocean structure and northern boundary-current
changes; large local effects do not establish that the fixed circulation is
physically correct.

### Splitting and artificial-boundary interpretation

Reversing the monthly operators gives **0.03143 K RMS on the core**, 18.60% of
the B−A core response. It remains **0.02883 K** after four boundary rings are
removed, and is 0.03745 K in the northern core. These differences are a
numerical uncertainty from the chosen coupling, not a second physical scenario.
The two operator orders do not bracket a known exact coupled solution, so their
difference is not an error bar with calibrated confidence. Advection subcycling
has not removed monthly splitting error.

The B−A response is slightly larger in the interior than on the full core:
0.17529 versus 0.16897 K RMS. Effects are not confined to artificial edges.
This does not prove that interior SST is independent of inflow: water can travel
beyond four cells over 700 days, and global diffusion communicates differences.
The independent subset inflow sensitivity of 0.01390 K is material but cannot be
scaled directly to global area or combined in quadrature with split sensitivity.

Outside-core B−A differences (0.02110 K RMS; maximum 0.45863 K) are expected
**diffusive coupling**, not evidence of advection being secretly applied there.
The advection step explicitly checks that it leaves every non-core temperature
unchanged; only the subsequent unchanged full-domain diffusion solve can spread
its influence. C has a different same-month timing of that spreading, explaining
some C−B differences outside the core.

### CFL, budgets, time and memory

| Hemisphere | Advection steps per month | Total / case | Maximum absolute-face CFL | Geometry timestep ceiling |
|---|---:|---:|---:|---:|
| North | 585–648 | 14,631 | 0.2499023 | 4,137.00 s |
| South | 636–704 | 15,895 | 0.2499077 | 3,807.57 s |

B and C use the identical step counts and geometry. Each step has two RK stages.
Actual step durations are shortened to divide each calendar month exactly.
Across both cases/hemispheres, the maximum advection relative budget residual is
**3.84×10⁻¹⁶**, the maximum whole-parent monthly residual **1.70×10⁻¹¹**, and
the existing D-stage physical solve residual is at most **4.91×10⁻⁹ W m⁻²**.
The unchanged solver's per-cell/cap residual and the added whole-month budget
are separate diagnostics; a D-stage residual does not pretend to include the
later advection stage.

Integrated B transport-stage budgets over the 23 months, in K m³:

| Hemisphere | External outward Fq integral | Divergence-correction integral | Advective content change |
|---|---:|---:|---:|
| North | +2.885162×10¹⁴ | +5.272938×10¹⁴ | +2.387776×10¹⁴ |
| South | +2.772409×10¹⁴ | +8.499521×10¹³ | −1.922457×10¹⁴ |

The change equals minus the first column plus the second, to rounding.
Multiplying by ρ₀cₚ=4,089,750 J m⁻³ K⁻¹ gives heat-content equivalents;
the net B advective-stage change is approximately +1.90304×10²⁰ J. This is the
sum of split-stage contributions, **not** B's final content minus A's: subsequent
forcing/damping/diffusion operate on a changed state. Full monthly signed
boundary terms and their correction are retained in each case's CSV/summary.

| Case | Total worker runtime | Advection adapter north / south | Peak worker RSS | Native monthly + initial/state NetCDF |
|---|---:|---:|---:|---:|
| A | 43.70 s | — | 851.9 MB | 39.109 MB |
| B | 985.48 s (16.42 min) | 276.47 / 672.71 s | 942.2 MB | 39.703 MB |
| C | 1,002.94 s (16.72 min) | 285.91 / 681.25 s | 943.6 MB | 39.367 MB |

Workers were launched concurrently on this Mac, with BLAS/OpenMP thread limits
of one, so wall times include competition and are not isolated performance
benchmarks. Total worker runtime includes source checks, geometry, integration
and native output; the adapter time includes boundary loading and advection
stepping but excludes the unchanged diffusion solve. RSS is each process's
observed high-water mark, not a claim that all peaks occurred simultaneously.
Python 3.11.6, NumPy 1.26.4 and SciPy 1.17.1 were used. No full-record runtime
or memory scaling has been validated.

### Storage and figures

Native storage is approximately **40 MB per case** for both hemispheres together,
including static fields and the initial state. B/C coverage NetCDF masks add
about 0.172 MB per case; all three cases' native/mask NetCDF total is 118.52 MB.
There are no intermediate temperature-stage files. Uncompressed monthly float32
SST grids would require 3.237 MB per integrated month across both hemispheres;
the actual saved files use the existing compression/chunking.

The compatibility-only B export under
[B/display/](../experiment_evidence/runs/global_muscl_advection_pilot/B/display) is **40.60 MB**, including
the manifest/geometry, static H and 24 monthly paired model/ERA5 buffers. It uses
the unchanged `sst-comparison-f32-v4` format and **exactly the current viewer's
128,762-cell grid**, with the same interval-end timestamps. It has not been
installed in the viewer. Current Cesium assets remain unchanged.

| Figure | Interpretation |
|---|---|
| [Coverage](../experiment_evidence/runs/global_advection_timestep_review/7day/coverage.png) | Complete vector, actual core, exterior halo and four-ring interior |
| [SST and differences](../experiment_evidence/runs/global_muscl_advection_pilot/SST_and_differences.png) | December 1980 model/ERA5, B−A and C−B |
| [Monthly skill and splitting](../experiment_evidence/runs/global_muscl_advection_pilot/monthly_skill_and_splitting.png) | Matched core RMSE, variance, mean and splitting effects by support group |

Maps use equirectangular coordinates; coverage percentages use spherical model
areas, not image pixel counts. Colour saturation is display-only and does not
clip any data. Machine-readable monthly statistics and unsaturated extrema are
in `diagnostics.json` and the case summaries.

### Readiness verdict

**Implementation/numerical pilot: successful. Full historical interpretation:
not yet justified.** The two-year requested cases are complete, but they provide
no skill-based reason to proceed automatically to the full record. Monthly
splitting sensitivity remains material and is a blocker to interpreting a longer
run as a precise advection response. A reviewed follow-up should first establish
coupled temporal convergence using the existing physical operators; no new split
or replacement diffusion method was introduced here.

The partial-coverage baseline-conditioned boundary prescription is explicit but
not a complete global circulation solution. Independent regional/global boundary
experiments and coverage review remain necessary. In addition, the fixed sources
are noncoeval (1979–2025 mean stresses, declared 1992–2002 Maximenko mean, fixed
de Boyer climatological H), surface geostrophic flow is used throughout H, and
the raw turbulent regression forcing is not the full observed surface heat flux.
The empirical damping may already represent some omitted processes; it was not
retuned. These physical assumptions are separate from the demonstrated numerical
budget closure. Subduction/obduction has not been silently introduced to repair
them. The full historical record remains unrun pending review.

## Provenance, monthly-only storage and reproduction

All products are under the ignored
[pilot directory](../experiment_evidence/runs/global_muscl_advection_pilot). `A/`, `B/` and `C/`
contain the existing northern/southern scientific NetCDF format, monthly CSV
diagnostics, configuration and provenance, summaries and process costs. B/C add
static compressed advection masks and compact coverage JSON. No RK2 stage,
substep sequence or additional restart cube is saved.

Native output preserves float64 January initial fields and the established
23 compressed float32 integrated monthly frames, together representing the
24 states. H, area, input validity, coordinates, exact bounds, labels and
variable definitions retain their existing format. Float64 state remains in
memory between monthly saves; float32 storage is never fed back into dynamics.
The existing 0.5° ocean-area-weighted display exporter can consume these files
without a new format or frontend change. Any compatibility export stays under
this experiment, never the current viewer's asset directory.

The circulation candidate SHA-256 remains
`75491b510183ea102b00a9e60b0a2473c32eaae6f344f34ef63f2bba90c21bfd`.
The top-level `pilot.json` binds the original baseline files, candidate, small
definition and processed NetCDF inputs with hashes. Per-case provenance retains
runtime physical configuration, code/source fingerprints, original preprocessing
metadata and environment. The post-run diagnostics rehash protected inputs.
The original inputs and historical baseline are never overwritten. Generated
figures, datasets and diagnostics remain out of Git.
