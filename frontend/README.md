# SST model viewer

Framework-free TypeScript, Vite and Cesium. The initial experiment is **📌 Static**.
Its fixed fields load from `public/data/static/`; no simulation, ERA5 monthly
buffer, Python runtime, ion token or remote imagery is required to view them.
WebGL and Node.js 22+ are required.

From the repository root, build ignored assets from retained scientific inputs:

```sh
python experiments/export_static_viewer.py
```

Then:

```sh
cd frontend
npm ci
npm run dev
npm test
npm run build
```

For interactive simulations, start `python -m uvicorn ssta_model.api:app --reload`
from the root. Vite proxies `/api` to port 8000. **Fast 0.5° SST simulation** is
the only simulation interface. Its seven independent controls, in order, are:
atmospheric heat forcing, Ekman heating, surface damping γ, horizontal advection,
variable Ekman circulation (PCs), obduction and horizontal diffusion κ. The viewer
starts atmospheric forcing, Ekman heating, advection and obduction ON, with
variable Ekman circulation OFF, at the original gamma and kappa=1000; new runs use
three-day coupling. Gamma/kappa zero disable their terms. Switching processes
never silently resets another switch. Tooltips explain the provisional surface
proxy, mean circulation retained when PC variability is off, and shared-face
net obduction with a zero subsurface **anomaly** reservoir.

All tendencies can be isolated. Ekman heating uses historical wind PCs even when
circulation variability or advection is off. New viewer obduction uses the paired
coarse face-divergence closure, including when advection is off; old API requests
for mean obduction-only retain the legacy native-derived closure. The simulation
panel remains visible across Static, Paint Drops and numbered previews. See the
[methods and validation](../docs/combined_preview.md).

Validated completions load **Model SSTA only**, in kelvin with a zero-centred
diverging scale, and enable the existing 24-month playback and picking.
Switching experiments resets to model SSTA. Dataset is hidden for previews;
Static retains its fixed-field Dataset menu and hides playback. Scientific
ERA5 comparisons, matched controls, budgets and provenance remain in stored
results with unchanged formats and cache identities. Existing completed previews
remain compatible; none need regeneration. The native damping UI/wiring is
removed; its standalone legacy data adapter and Python research/API functionality remain.
See the [scientific implementation](../docs/time_varying_ekman_implementation.md).

`data/static.ts` validates fixed metadata and loads individual float32 fields on
demand. `data/experiments.ts` validates future result geometry against Static;
`comparison.ts` retains the v4 monthly format and three-buffer cache. `main.ts`
wires the selected collection to the existing globe, picking, legends, controls
and playback. Static creates no playback controller and supplies no date.

The 128,762 existing half-degree tiles and their coastline membership are
unchanged. Native scientific calculations remain quarter-degree. Source-derived Static
diagnostics are labelled as displayed on the half-degree viewer grid; the redundant
native-only MUSCL layer is hidden, while actual half-degree preview support remains. Static H, vectors, signed rates, support
fractions and coarse obduction coefficients have different documented aggregation
rules. Land is bare where tiles were never present; missing scientific values
within tiles are grey. Colours may saturate at percentile limits, but tooltips
retain full values. Signed rates use a zero-centred diverging scale.

Static assets and scientific outputs are generated and Git-ignored. They are
independently rebuildable from authoritative H/circulation products, without
historical result cubes. The [reset report](../docs/experiment_reset_and_static_viewer.md)
contains field definitions, units, source hashes, evidence, limitations and
storage accounting. The historical v4 exporter and older analysis code remain
available for deliberate reproduction, after their documented inputs are restored.

The permanent entries are **📌 Static** (default), **📌 Paint Drops** and
**📌 Baseline SST**.
Paint Drops has a Dataset selector for Atlantic, North Pacific, South Atlantic
and Southern Indian; switching regions pauses and resets playback to the initial
frame. All four retain their original manifests, five-year outputs and fixed
0–1 K scale, protected from Clear Experiments. All use mean geostrophy plus mean and
hemisphere-specific historical-PC Ekman transport. The original Atlantic output
is verified and preserved unchanged. New one-time +1 K centre-selection windows:
North Pacific 38–42°N, 162–158°W; South Atlantic 42–38°S, 17–13°W;
Southern Indian 47–43°S, 83–87°E. Every 4° square and its 2° surrounding buffer
passed the same strict support check; no location was chosen by animation quality.
Exact wet cells and actual parent-footprint bounds are in the generated audit.
The centre-selection windows differ from physical grouped-cell edges by 0.125°;
no values or coastlines were moved to change that convention. Each runs continuously
from 1 February 1979 to 1 February 1984 (1,826 elapsed days), saving 262 initial,
weekly and exact-final snapshots. No surface forcing, damping, diffusion,
ERA5 initialization or vertical exchange is applied. The unmodified MUSCL
operator keeps its divergence correction and zero incoming anomaly at open
supported-core boundaries. Total anomaly content need not be conserved in
divergent flow. The old two 90-day products are archived locally as evidence,
not registered as current experiments.

Generate once with `python experiments/run_atlantic_paint_drop.py` from the root;
verify existing hashes with the same command plus `--verify`. Retained preview
and original PC-Ekman inputs are required. NumPy is supported; a local C compiler
enables existing acceleration. The command refuses to overwrite pinned evidence.
Generate new regions sequentially, without touching Atlantic:

```sh
python experiments/run_regional_paint_drop.py --region north_pacific
python experiments/run_regional_paint_drop.py --region south_atlantic
python experiments/run_regional_paint_drop.py --region southern_indian
python experiments/audit_regional_paint_drops.py
```

The regional command accepts `--verify` and refuses to overwrite evidence. The
last command verifies all original outputs, writes per-frame JSON/CSV and four
figures to `runs/paint_drop_audit/`, and performs bounded 30-day CFL and seven-day
native/coarse comparisons for Atlantic and South Atlantic. It never reruns the
five-year Atlantic experiment. The shared driver loads the correct NH/SH PCs,
spools only saved float64 snapshots, and processes one region at a time.

The independent `configs/pinned_experiments.toml` registry persists across history
clearing/restarts. Generated products and compact diagnostics remain ignored
under `runs/pinned_experiments/`; missing/damaged assets report regeneration instructions.

Disposable previews use persistent **1–5 display slots**, sorted numerically.
Surviving UUIDs keep their numbers; a sixth completion reuses the vacated slot.
Stored scientific names, UUIDs and results remain unchanged. **Clear Experiments**
confirms the server-calculated eligible count before deletion, refreshes the
list, and returns a deleted selection to Static. Clearing all disposables
releases every slot, so the next completion is **1**. Pinned entries, protected
evidence, active jobs/downloads, source data and shared caches are preserved.

Model-only previews now load the saved model frame nearest the true elapsed-time
midpoint (earlier frame wins a tie), excluding nonfinite/missing model values.
Its population supplies p2–p98 limits for the whole animation; the existing
diverging scale makes them symmetric around physical zero. Percentile sliders
use this fixed population; Reset restores p2–p98 from it. The reference calculation
is documented here rather than repeated in the panel. Degenerate/indistinguishable percentiles
(within 32 machine epsilons times max(1, absolute endpoints)) use display-only
symmetric brackets of ±max(1 K, absolute finite midpoint extrema), preserving zero
without changing or filling scientific values. Existing saved results are read
safely; no exporter schema, scientific cache identity or simulation is changed.

All paint-drop metadata records midpoint percentiles (reference 30 July 1981,
nearest 2 August); sparse signals retain the fixed sequential **0–1 K** exception
through all five years. Atlantic p98 is only about 5.8×10⁻¹⁰ K.
Automatic rescaling and percentile controls are locked for this sparse diagnostic;
its declining amplitude is never brightened by renormalisation. Tooltips retain
actual kelvin values, including zero and explicit missing support.

The audit distinguishes source-classified land, unsupported/stencil-fringe ocean
and the artificial extratropical fringe. Distances to open-face midpoints are
in great-circle km; grid distances are periodic Manhattan indices, not flow paths.
Land proximity uses original ERA5 land-cell centres, not missing velocity masks.
Weekly boundary-contact timing is only resolved to saved snapshots; the exact
integrated export comes from RK budgets. Its geographical split cannot be uniquely
recovered from the original weekly states. Peak reduction alone does not measure
heat loss or a unique numerical diffusivity. Area- and volume-weighted spherical
centroids are separate diagnostics; broad/multilobed centroids are not parcels.
Short timestep sensitivity is small, but native/coarse differences are appreciable:
the current scheme is stable, not established as five-year spatially converged.


Ekman heating retains the unchanged [Task 2A](../docs/ekman_mean_gradient_forcing.md)
coefficients and provisional ERA5 surface proxy. It is ON in new viewer defaults;
omitted API flags remain off. Normal midpoint p2–p98 colours and pinned paint-drop
0–1 K colours are unchanged. Every request, status, manifest and scientific run
records the independent settings; an incompatible legacy exchange closure is
rejected explicitly rather than silently changed.


**📌 Baseline SST** is a permanent five-year ordinary SST sequence, alongside
Static and Paint Drops and ahead of numbered previews. It has 61 states from the
January 1979 initialization (1 February 1979) through the January 1984 integration
endpoint (1 February 1984). Its fixed mean circulation excludes PC velocity
anomalies, while historical PCs still drive turbulent forcing and Ekman heating.
It uses normal zero-centred midpoint p2–p98 colours, not paint-drop fixed colours.
The simulation panel continues creating unchanged two-year previews; it does not
edit the protected baseline. Clear Experiments/retention never include baseline
files. See [definition, launch and verification](../docs/baseline_sst.md).

Baseline SST and ordinary SST information panels show one experiment title, the
actual first/last state timestamps and resolution, rounded γ/κ with units, and
five process ON/OFF statuses. Long descriptions, closure details and colour-reference
methodology remain in manifests, scientific outputs and the documentation rather
than the panel. Static and Paint Drops retain their field-specific information.
