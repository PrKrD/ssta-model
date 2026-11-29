import { DEFAULT_GAMMA, runSimulation, validateGamma } from "../data/interactive";
import type { InteractiveData } from "../data/interactive";
import type { GridGeometry } from "../data/field";
import { runPreview, validatePreview } from "../data/preview";
import type { GeometryReference } from "../data/experiments";
import type { ExperimentData } from "../data/experiments";

export class DampingControls {
  private events = new AbortController();
  private request = new AbortController();
  private destroyed = false;
  constructor(element: HTMLElement, grid: GridGeometry, onComplete: (data: InteractiveData)=>Promise<void>, preview?: {baseline: GeometryReference; onComplete: (data: ExperimentData)=>Promise<void>}) {
    element.innerHTML = `<form>
      <label class="control">Simulation mode <select id="simulation-mode"><option value="damping">Native 0.25° · damping only</option>${preview ? '<option value="preview">Fast 0.5° interactive preview</option>' : ''}</select></label>
      <label class="control" for="damping-slider">Surface damping γ <span class="help">(W m⁻² K⁻¹)</span></label>
      <div class="damping-values">
        <input id="damping-slider" aria-label="Surface damping slider" type="range" min="0" max="40" step="1" value="16">
        <input aria-label="Surface damping value" type="number" min="0" max="40" step="any" value="${DEFAULT_GAMMA}" required>
      </div>
      <div id="preview-parameters" hidden>
        <label class="control">Horizontal diffusivity κ (m²/s) <input id="preview-kappa" aria-label="Horizontal diffusivity" type="number" min="0" max="5000" step="any" value="1000" required></label>
        <label class="control">Ocean process <select id="preview-process"><option value="advection">Horizontal advection only</option><option value="none">No ocean circulation process</option><option value="obduction">Obduction only</option></select></label>
        <label id="ekman-control" class="control">Ekman forcing <select id="ekman-forcing" aria-label="Ekman forcing"><option value="mean">Fixed mean Ekman stress</option><option value="pc">Mean + PC-reconstructed monthly stress</option></select></label>
        <p id="obduction-explanation" class="help" hidden>Obduction-only assumes incoming subsurface water has zero SST anomaly. Unsupported circulation keeps the original SST physics.</p>
        <p class="help">0.5° approximate preview · coupling ≤7 days · matched control.</p>
      </div>
      <button type="submit">Run Simulation</button>
      <p role="status" class="help" aria-live="polite">Fixed January 1979–December 1980 experiment.</p>
    </form>`;
    const form=element.querySelector("form")!,slider=element.querySelector<HTMLInputElement>('input[type="range"]')!,number=element.querySelector<HTMLInputElement>('input[type="number"]')!,button=element.querySelector("button")!;
    const mode=element.querySelector<HTMLSelectElement>("#simulation-mode")!,kappa=element.querySelector<HTMLInputElement>("#preview-kappa")!,process=element.querySelector<HTMLSelectElement>("#preview-process")!;
    const ekman=element.querySelector<HTMLSelectElement>("#ekman-forcing")!;
    const switches=()=>({advection:process.value === "advection",obduction:process.value === "obduction",ekman_forcing:process.value === "advection" ? ekman.value as "mean"|"pc" : "mean" as const});
    const statusLine = element.querySelector<HTMLParagraphElement>('p[role="status"]')!;
    const options={signal:this.events.signal};
    kappa.required=false;
    process.addEventListener("change",()=>{element.querySelector<HTMLElement>("#obduction-explanation")!.hidden=process.value !== "obduction";element.querySelector<HTMLElement>("#ekman-control")!.hidden=process.value !== "advection";ekman.disabled=process.value !== "advection";},options);
    mode.addEventListener("change",()=>{element.querySelector<HTMLElement>("#preview-parameters")!.hidden=mode.value !== "preview";kappa.required=mode.value === "preview";},options);
    if(preview){mode.value="preview";element.querySelector<HTMLElement>("#preview-parameters")!.hidden=false;kappa.required=true;}
    slider.addEventListener("input",()=>{number.value=slider.value;},options);
    number.addEventListener("input",()=>{if(Number.isFinite(number.valueAsNumber))slider.value=String(Math.round(number.valueAsNumber));},options);
    form.addEventListener("submit",event=>{
      event.preventDefault();
      if(button.disabled)return;
      let gamma: number;
      try {gamma=validateGamma(number.valueAsNumber);} catch(error) {statusLine.textContent=String(error);return;}
      if (mode.value === "preview") {try {validatePreview({gamma_w_m2_k:gamma,kappa_m2_s:kappa.valueAsNumber,...switches()});} catch(error) {statusLine.textContent=String(error);return;}}
      button.disabled=slider.disabled=number.disabled=mode.disabled=kappa.disabled=process.disabled=ekman.disabled=true;
      statusLine.textContent="Starting simulation…";
      this.request=new AbortController();
      const onStatus=(message:string)=>{if(!this.destroyed)statusLine.textContent=message;};
      const request = mode.value === "preview" && preview
        ? runPreview({gamma_w_m2_k:gamma,kappa_m2_s:kappa.valueAsNumber,...switches()},preview.baseline,onStatus,this.request.signal).then(async data=>{if(!this.destroyed)await preview.onComplete(data);})
        : runSimulation(gamma,grid,onStatus,this.request.signal).then(async data=>{if(!this.destroyed)await onComplete(data);});
      void request.then(()=>{if(!this.destroyed)statusLine.textContent=`Loaded 24 monthly states · γ = ${gamma} W m⁻² K⁻¹.`;})
        .catch(error=>{if(!this.destroyed)statusLine.textContent=`Unable to run simulation: ${String(error)}`;})
        .finally(()=>{if(!this.destroyed)button.disabled=slider.disabled=number.disabled=mode.disabled=kappa.disabled=process.disabled=false;ekman.disabled=process.value !== "advection";});
    },options);
  }
  destroy(): void {this.destroyed=true;this.events.abort();this.request.abort();}
}
