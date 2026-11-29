import { DEFAULT_GAMMA, runPreview, validatePreview } from "../data/preview";
import type { GeometryReference, ExperimentData } from "../data/experiments";

export class DampingControls {
  private events = new AbortController();
  private request = new AbortController();
  private destroyed = false;
  constructor(element: HTMLElement, baseline: GeometryReference, onComplete: (data: ExperimentData)=>Promise<void>) {
    element.innerHTML = `<form>
      <h2>Fast 0.5° SST simulation</h2>
      <label class="control process-toggle"><input id="atmospheric-forcing" type="checkbox" checked> Atmospheric heat forcing</label>
      <label class="control process-toggle" title="Anomalous historical PC Ekman transport across the provisional annual ERA5 surface-temperature gradient; independent of anomaly advection or circulation variability."><input id="ekman-mean-gradient" type="checkbox" checked> Ekman heating</label>
      <label class="control" for="damping-slider">Surface damping γ <span class="help">(W m⁻² K⁻¹)</span></label>
      <div class="damping-values">
        <input id="damping-slider" aria-label="Surface damping slider" type="range" min="0" max="40" step="1" value="16">
        <input aria-label="Surface damping value" type="number" min="0" max="40" step="any" value="${DEFAULT_GAMMA}" required>
      </div>
      <label class="control process-toggle"><input id="preview-advection" type="checkbox" checked> Horizontal advection</label>
      <label class="control process-toggle" title="ON adds monthly PC Ekman anomalies to mean geostrophy and mean Ekman transport. OFF retains the mean circulation; it does not turn off Ekman heating."><input id="variable-ekman" type="checkbox" checked> Variable Ekman circulation (PCs)</label>
      <label class="control process-toggle" title="Net upward exchange inferred from the same coarse horizontal face transports; zero subsurface temperature anomaly. Also uses the paired monthly closure when advection is off. Artificial core edges influence these provisional rates."><input id="preview-obduction" type="checkbox" checked> Obduction</label>
      <label class="control">Horizontal diffusion κ (m²/s) <input id="preview-kappa" aria-label="Horizontal diffusivity" type="number" min="0" max="5000" step="any" value="1000" required></label>
      <p class="help">Fixed H · January 1979 initialization · historical atmospheric PCs · zero subsurface anomaly · 0.5° preview</p>
      <p class="help">Net coarse-cell exchange · coupling ≤3 days · matched control · exploratory fixed-layer proxy, not observationally validated.</p>
      <button type="submit">Run Simulation</button>
      <p role="status" class="help" aria-live="polite">Fixed January 1979–December 1980 experiment.</p>
    </form>`;
    const form=element.querySelector("form")!, slider=element.querySelector<HTMLInputElement>('input[type="range"]')!, number=element.querySelector<HTMLInputElement>('input[type="number"]')!, button=element.querySelector("button")!;
    const kappa=element.querySelector<HTMLInputElement>("#preview-kappa")!;
    const check=(id:string)=>element.querySelector<HTMLInputElement>(`#${id}`)!;
    const atmospheric=check("atmospheric-forcing"), heating=check("ekman-mean-gradient"), advection=check("preview-advection"), variable=check("variable-ekman"), obduction=check("preview-obduction");
    const inputs=[slider,number,kappa,atmospheric,heating,advection,variable,obduction];
    const statusLine=element.querySelector<HTMLParagraphElement>('p[role="status"]')!;
    const options={signal:this.events.signal};
    slider.addEventListener("input",()=>{number.value=slider.value;},options);
    number.addEventListener("input",()=>{if(Number.isFinite(number.valueAsNumber))slider.value=String(Math.round(number.valueAsNumber));},options);
    form.addEventListener("submit",event=>{
      event.preventDefault();
      if(button.disabled)return;
      const parameters={gamma_w_m2_k:number.valueAsNumber,kappa_m2_s:kappa.valueAsNumber,
        atmospheric_forcing:atmospheric.checked,ekman_mean_gradient:heating.checked,
        advection:advection.checked,ekman_forcing:variable.checked ? "pc" as const : "mean" as const,
        obduction:obduction.checked,obduction_scheme:"paired" as const,max_coupling_days:3};
      try {validatePreview(parameters);} catch(error) {statusLine.textContent=String(error);return;}
      inputs.forEach(input=>{input.disabled=true;});button.disabled=true;
      statusLine.textContent="Starting simulation…";
      this.request=new AbortController();
      const onStatus=(message:string)=>{if(!this.destroyed)statusLine.textContent=message;};
      void runPreview(parameters,baseline,onStatus,this.request.signal)
        .then(async data=>{if(!this.destroyed){await onComplete(data);statusLine.textContent=`Loaded 24 monthly states · γ = ${parameters.gamma_w_m2_k} W m⁻² K⁻¹.`;}})
        .catch(error=>{if(!this.destroyed)statusLine.textContent=`Unable to run simulation: ${String(error)}`;})
        .finally(()=>{if(!this.destroyed){inputs.forEach(input=>{input.disabled=false;});button.disabled=false;}});
    },options);
  }
  destroy(): void {this.destroyed=true;this.events.abort();this.request.abort();}
}
