import { DEFAULT_GAMMA, runPreview, validatePreview } from "../data/preview";
import type { GeometryReference, ExperimentData } from "../data/experiments";

export class DampingControls {
  private events = new AbortController();
  private request = new AbortController();
  private destroyed = false;
  constructor(element: HTMLElement, baseline: GeometryReference, onComplete: (data: ExperimentData)=>Promise<void>) {
    element.innerHTML = `<form>
      <h2>Fast 0.5° SST simulation</h2>
      <label class="control" for="damping-slider">Surface damping γ <span class="help">(W m⁻² K⁻¹)</span></label>
      <div class="damping-values">
        <input id="damping-slider" aria-label="Surface damping slider" type="range" min="0" max="40" step="1" value="16">
        <input aria-label="Surface damping value" type="number" min="0" max="40" step="any" value="${DEFAULT_GAMMA}" required>
      </div>
      <div id="preview-parameters">
        <label class="control">Horizontal diffusivity κ (m²/s) <input id="preview-kappa" aria-label="Horizontal diffusivity" type="number" min="0" max="5000" step="any" value="1000" required></label>
        <label class="control">Ocean process <select id="preview-process"><option value="none">No ocean circulation</option><option value="advection" selected>Horizontal advection</option><option value="obduction">Obduction</option><option value="combined">Advection + obduction — not yet available</option></select></label>
        <label id="ekman-control" class="control">Ekman forcing <select id="ekman-forcing" aria-label="Ekman forcing"><option value="mean">Fixed mean Ekman stress</option><option value="pc" selected>Mean + PC-reconstructed monthly stress</option></select></label>
        <label id="ekman-gradient-control" class="control" hidden><span><input id="ekman-mean-gradient" type="checkbox"> Anomalous Ekman heating across mean temperature gradient</span><span class="help">Optional · provisional ERA5 surface-temperature proxy, not a depth-average. Unsupported source areas remain labelled missing.</span></label>
        <p id="combined-explanation" class="help" role="note" hidden>Combined advection and obduction is not implemented yet. The horizontal and vertical transport budgets must be made consistent before this experiment can run.</p>
        <p id="obduction-explanation" class="help" hidden>Obduction-only assumes incoming subsurface water has zero SST anomaly. Unsupported circulation keeps the original SST physics.</p>
        <p class="help">0.5° approximate preview · coupling ≤7 days · matched control.</p>
      </div>
      <button type="submit">Run Simulation</button>
      <p role="status" class="help" aria-live="polite">Fixed January 1979–December 1980 experiment.</p>
    </form>`;
    const form=element.querySelector("form")!,slider=element.querySelector<HTMLInputElement>('input[type="range"]')!,number=element.querySelector<HTMLInputElement>('input[type="number"]')!,button=element.querySelector("button")!;
    const kappa=element.querySelector<HTMLInputElement>("#preview-kappa")!,process=element.querySelector<HTMLSelectElement>("#preview-process")!;
    const ekman=element.querySelector<HTMLSelectElement>("#ekman-forcing")!;
    const gradient=element.querySelector<HTMLInputElement>("#ekman-mean-gradient")!;
    const switches=()=>({...gradient.checked ? {ekman_mean_gradient:true} : {},advection:process.value === "advection",obduction:process.value === "obduction",ekman_forcing:process.value === "advection" ? ekman.value as "mean"|"pc" : "mean" as const});
    const statusLine = element.querySelector<HTMLParagraphElement>('p[role="status"]')!;
    const options={signal:this.events.signal};
    const updateProcess=()=>{
      const combined=process.value === "combined";
      button.disabled=combined;
      element.querySelector<HTMLElement>("#combined-explanation")!.hidden=!combined;
      element.querySelector<HTMLElement>("#obduction-explanation")!.hidden=process.value !== "obduction";
      element.querySelector<HTMLElement>("#ekman-control")!.hidden=process.value !== "advection";
      ekman.disabled=process.value !== "advection";
      const supportsGradient=process.value === "advection" && ekman.value === "pc";
      element.querySelector<HTMLElement>("#ekman-gradient-control")!.hidden=!supportsGradient;
      gradient.disabled=!supportsGradient;
      if(!supportsGradient)gradient.checked=false;
    };
    process.addEventListener("change",updateProcess,options);
    ekman.addEventListener("change",updateProcess,options);
    updateProcess();
    slider.addEventListener("input",()=>{number.value=slider.value;},options);
    number.addEventListener("input",()=>{if(Number.isFinite(number.valueAsNumber))slider.value=String(Math.round(number.valueAsNumber));},options);
    form.addEventListener("submit",event=>{
      event.preventDefault();
      if(button.disabled || process.value === "combined")return;
      const gamma=number.valueAsNumber;
      const parameters={gamma_w_m2_k:gamma,kappa_m2_s:kappa.valueAsNumber,...switches()};
      try {validatePreview(parameters);} catch(error) {statusLine.textContent=String(error);return;}
      button.disabled=slider.disabled=number.disabled=kappa.disabled=process.disabled=ekman.disabled=gradient.disabled=true;
      statusLine.textContent="Starting simulation…";
      this.request=new AbortController();
      const onStatus=(message:string)=>{if(!this.destroyed)statusLine.textContent=message;};
      const request = runPreview(parameters,baseline,onStatus,this.request.signal)
        .then(async data=>{if(!this.destroyed)await onComplete(data);});
      void request.then(()=>{if(!this.destroyed)statusLine.textContent=`Loaded 24 monthly states · γ = ${gamma} W m⁻² K⁻¹.`;})
        .catch(error=>{if(!this.destroyed)statusLine.textContent=`Unable to run simulation: ${String(error)}`;})
        .finally(()=>{if(!this.destroyed){slider.disabled=number.disabled=kappa.disabled=process.disabled=false;updateProcess();}});
    },options);
  }
  destroy(): void {this.destroyed=true;this.events.abort();this.request.abort();}
}
