# SST model viewer

Framework-free TypeScript, Vite and Cesium. The initial experiment is **Static**.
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
Horizontal advection offers fixed mean Ekman stress (default) or mean plus
PC-reconstructed monthly stress; other processes hide that choice.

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
