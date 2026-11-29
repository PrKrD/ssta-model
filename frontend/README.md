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
from the root. Vite proxies `/api` to port 8000. Select control, advection only or
obduction only, set gamma/kappa and press **Run Simulation**. Combined ocean
processes remain rejected. A validated completion appears with a concise name,
loads automatically, and enables 24-month playback, ERA5 comparison and matched
control differences. Static remains available. Native damping-only mode is also
retained; it uses the same standalone geometry. Under horizontal advection,
**Ekman forcing** defaults to fixed mean stress and can select mean plus
PC-reconstructed monthly stress. That choice is hidden for control/obduction.
Only validated completed simulations are listed, with concise Mean advection /
Variable Ekman names. See the [implementation and comparisons](../docs/time_varying_ekman_implementation.md).

`data/static.ts` validates fixed metadata and loads individual float32 fields on
demand. `data/experiments.ts` validates future result geometry against Static;
`comparison.ts` retains the v4 monthly format and three-buffer cache. `main.ts`
wires the selected collection to the existing globe, picking, legends, controls
and playback. Static creates no playback controller and supplies no date.

The 128,762 existing half-degree tiles and their coastline membership are
unchanged. Native scientific calculations remain quarter-degree; preview support
is explicitly labelled half-degree. Static H, vectors, signed rates, support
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
