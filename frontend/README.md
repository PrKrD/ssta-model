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
the only simulation interface: set gamma/kappa, choose no ocean circulation,
horizontal advection (default), or obduction, then press **Run Simulation**.
**Advection + obduction — not yet available** is selectable for explanation,
but disables Run and sends no request. The API independently rejects that combination.
Horizontal advection offers fixed mean Ekman stress or mean plus
PC-reconstructed monthly stress (default); other processes hide that choice.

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

The permanent entries are **📌 Static** (default) and **📌 Atlantic Paint Drop**.
The single paint-drop run uses mean geostrophy plus mean and historical-PC Ekman
transport; its one-time +1 K square spans 38–42°N, 42–38°W. It runs continuously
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
use this fixed population; Reset restores p2–p98 from it. The reference timestamp
appears in visualisation metadata. Degenerate/indistinguishable percentiles
(within 32 machine epsilons times max(1, absolute endpoints)) use display-only
symmetric brackets of ±max(1 K, absolute finite midpoint extrema), preserving zero
without changing or filling scientific values. Existing saved results are read
safely; no exporter schema, scientific cache identity or simulation is changed.

Paint-drop metadata records midpoint percentiles (reference 30 July 1981,
nearest 2 August). Its p98 is only about 5.8×10⁻¹⁰ K because the signal is sparse,
so it retains the fixed sequential **0–1 K** exception through all five years.
Automatic rescaling and percentile controls are locked for this sparse diagnostic;
its declining amplitude is never brightened by renormalisation. Tooltips retain
actual kelvin values, including zero and explicit missing support.
