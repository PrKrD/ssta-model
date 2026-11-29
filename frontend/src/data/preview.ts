import { ExperimentData, type ExperimentEntry } from "./experiments";
import type { GeometryReference } from "./experiments";
export const DEFAULT_GAMMA = 16.072239642825945;
export function validateGamma(value: number): number {
  if (!Number.isFinite(value) || value < 0 || value > 40) throw new Error("Surface damping must be a number from 0 to 40 W m⁻² K⁻¹.");
  return value;
}

export interface PreviewParameters { gamma_w_m2_k: number; kappa_m2_s: number; advection: boolean; obduction?: boolean; ekman_forcing?: "mean" | "pc"; ekman_mean_gradient?: boolean }
export function validatePreview(p: PreviewParameters): PreviewParameters {
  validateGamma(p.gamma_w_m2_k);
  if (!Number.isFinite(p.kappa_m2_s) || p.kappa_m2_s < 0 || p.kappa_m2_s > 5000 || typeof p.advection !== "boolean") throw new Error("Preview requires diffusivity from 0 to 5000 m²/s and an advection switch.");
  if ((p.obduction !== undefined && typeof p.obduction !== "boolean") || (p.advection && p.obduction)) throw new Error("Select advection only or obduction only; the combined experiment is not supported.");
  if ((p.ekman_forcing !== undefined && !["mean","pc"].includes(p.ekman_forcing)) || (p.ekman_forcing === "pc" && !p.advection)) throw new Error("PC Ekman variability requires horizontal advection only.");
  if ((p.ekman_mean_gradient !== undefined && typeof p.ekman_mean_gradient !== "boolean") || (p.ekman_mean_gradient && (!p.advection || p.obduction || p.ekman_forcing !== "pc"))) throw new Error("Ekman mean-gradient heating requires PC advection with obduction disabled.");
  return p;
}
async function json(response: Response): Promise<Record<string, unknown>> {
  const body = await response.json();
  if (!response.ok) throw new Error(typeof body.detail === "string" ? body.detail : `Preview API error (${response.status}).`);
  return body;
}
export async function runPreview(p: PreviewParameters, baseline: GeometryReference, onStatus: (status: string)=>void, signal: AbortSignal,
  fetcher: typeof fetch = fetch, wait: ()=>Promise<void> = ()=>new Promise(resolve=>setTimeout(resolve,1000))): Promise<ExperimentData> {
  validatePreview(p);
  const started = await json(await fetcher("/api/run",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify({mode:"preview",...p}),signal}));
  const id = started.run_id;
  if (typeof id !== "string" || !/^[a-f0-9]{32}$/.test(id)) throw new Error("Invalid preview run ID.");
  for (;;) {
    if (signal.aborted) throw new Error("Preview loading cancelled; the server job may still finish.");
    const state = await json(await fetcher(`/api/status/${id}`,{signal}));
    if (state.mode !== "preview" || state.gamma_w_m2_k !== p.gamma_w_m2_k || state.kappa_m2_s !== p.kappa_m2_s || state.advection !== p.advection || (state.obduction ?? false) !== (p.obduction ?? false) || (state.ekman_forcing ?? "mean") !== (p.ekman_forcing ?? "mean") || (state.ekman_mean_gradient ?? false) !== (p.ekman_mean_gradient ?? false)) throw new Error("Preview status parameters differ from request.");
    if (state.status === "failed") throw new Error(String(state.error ?? "Preview failed."));
    if (state.status === "completed") break;
    if (state.status !== "queued" && state.status !== "running") throw new Error("Invalid preview status.");
    onStatus(state.status === "queued" ? "Preview queued…" : "Running 0.5° preview: matched control, model and display preparation…");
    await wait();
  }
  const result = await json(await fetcher(`/api/results/${id}`,{signal}));
  if (result.dataset_url !== `/api/results/${id}/manifest.json`) throw new Error("Invalid preview dataset URL.");
  onStatus("Loading completed 0.5° preview…");
  const name = typeof result.name === "string" ? result.name : `0.5° interactive preview · γ=${Number(p.gamma_w_m2_k.toPrecision(6))} · κ=${p.kappa_m2_s} · ${p.obduction ? "obduction only" : p.advection ? "advection only" : "control"}`;
  const entry: ExperimentEntry = {id:`preview_${id}`,name,manifestUrl:String(result.dataset_url),controlUrl:`/api/results/${id}/control/manifest.json`,coverageUrl:`/api/results/${id}/${p.obduction ? "obduction_coverage" : "coverage"}.bin`,obductionGammaUrl:p.obduction ? `/api/results/${id}/obduction_gamma.bin` : null};
  const data = await ExperimentData.load(entry,baseline,(input,init)=>fetcher(input,{...init,signal}));
  const manifest = data.data.manifest as typeof data.data.manifest & {parameters:PreviewParameters};
  if (!manifest.parameters || Object.entries(p).some(([key,value])=>manifest.parameters[key as keyof PreviewParameters] !== value) || manifest.months.length !== 24 || manifest.months[0] !== "1979-01" || manifest.months[23] !== "1980-12") throw new Error("Completed preview does not match requested parameters/calendar.");
  return data;
}
