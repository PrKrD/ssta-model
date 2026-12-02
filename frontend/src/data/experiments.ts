import { midpointColours, type MidpointColours } from "./midpointColours";
import { loadComparison, type ComparisonData, type ComparisonLayer, type FixedLayerId } from "./comparison";
import { validateField, type NumericalField, type GridGeometry } from "./field";

export interface GeometryReference {manifest:{grid:GridGeometry}}

export type ExperimentLayer = FixedLayerId | ComparisonLayer | "response" | "coverage" | "obduction_gamma" | "baseline_difference" | "advection" | "obduction" | "prognostic_advection" | "historical_advection";
export interface ExperimentEntry { kind?: "paint-drop" | "sst" | "transport-audit"; pinned?: boolean; available?: boolean; error?: string | null; id: string; name: string; manifestUrl: string; controlUrl: string | null; coverageUrl: string | null; obductionGammaUrl?: string | null }
export interface PaintDropCollection { id: string; name: string; kind: "paint-drop-collection"; pinned: true; datasets: ExperimentEntry[] }
export interface Catalogue { experiments: (ExperimentEntry | PaintDropCollection)[]; responsePopulation: number[] | null }

export async function loadCatalogue(fetcher: typeof fetch = fetch): Promise<Catalogue> {
  const response = await fetcher("/api/experiments", { cache: "no-cache" });
  if (!response.ok) throw new Error("Local experiment API unavailable");
  const data = await response.json() as Catalogue;
  const validName = (e: {id:string;name:string}) => /^[a-z_][a-z0-9_]*$/.test(e.id) && !!e.name?.trim();
  const validEntry = (e: ExperimentEntry) => validName(e) && e.manifestUrl === (e.id.startsWith("preview_") && /^[a-f0-9]{32}$/.test(e.id.slice(8)) ? `/api/results/${e.id.slice(8)}/manifest.json` : `/api/experiments/${e.id}/manifest.json`);
  const seen = new Set<string>();
  const unique = (id: string) => { if (seen.has(id)) return false; seen.add(id); return true; };
  if (!Array.isArray(data.experiments) || data.experiments.some(e => {
    if (!validName(e) || !unique(e.id)) return true;
    if (e.kind !== "paint-drop-collection") return !validEntry(e);
    return e.pinned !== true || !Array.isArray(e.datasets) || !e.datasets.length || e.datasets.some(child => child.kind !== "paint-drop" || child.pinned !== true || !validEntry(child) || !unique(child.id));
  })) throw new Error("Invalid experiment catalogue");
  if (data.responsePopulation !== null && (!Array.isArray(data.responsePopulation) || !data.responsePopulation.length || data.responsePopulation.some((v,i) => !Number.isFinite(v) || (i>0 && v<data.responsePopulation![i-1])))) throw new Error("Invalid response colour population");
  return data;
}

export class ExperimentData {
  private tendencyFrames = new Map<string,Promise<NumericalField>>();
  private supportNotes?: Promise<Readonly<Record<string,string>>>;
  get fixedLayer(): boolean {return !!this.data.manifest.fixedLayer;}
  private preciseFrames = new Map<number,Promise<ArrayBuffer>>();
  get blendedAdvection(): boolean {return this.data.manifest.historicalTransport?.format==="s04-layers-v1";}
  get refinedBaseline(): boolean {return !!this.data.manifest.refinedBaseline;}
  layerOptions(): [string,string][] {
    if(this.data.manifest.fixedLayer)return this.data.manifest.fixedLayer.layers.map(l=>[l.id,l.name]);
    const temperatures:[string,string][]=[["model","Model anomaly"],["era5","ERA5 anomaly"],["baseline_difference","Difference from baseline"],["difference","Difference from ERA5"]];
    if(this.refinedBaseline)return temperatures;
    return [...temperatures,...(this.blendedAdvection ? [["advection","Total blended advection tendency"],["prognostic_advection","Weighted prognostic advection tendency"],["historical_advection","Weighted historical advection tendency"],["obduction","Prognostic obduction tendency"]] as [string,string][] : [["advection","Advection tendency"],["obduction","Obduction tendency"]] as [string,string][])];
  }
  get historicalTransport(): boolean { return !!(this.data.manifest.historicalTransport || this.data.manifest.refinedBaseline || this.data.manifest.fixedLayer); }
  population(layer:ExperimentLayer): readonly number[] {
    if(this.data.manifest.fixedLayer){const v=this.data.manifest.fixedLayer.populations[layer as FixedLayerId];if(!v)throw new Error("Unknown fixed-layer scale");return v;}
    const refined=this.data.manifest.refinedBaseline?.populations;
    if(refined)return refined[layer === "model" || layer === "era5" ? "anomaly" : "difference"];
    const fixed=this.data.manifest.historicalTransport?.populations;
    return fixed ? fixed[layer === "model" || layer === "era5" ? "anomaly" : layer === "prognostic_advection" || layer === "historical_advection" ? "advection" : layer === "advection" || layer === "obduction" ? layer : "difference"] : this.colourReference.population;
  }
  private coverage: Promise<NumericalField> | undefined;
  private coefficient: Promise<NumericalField> | undefined;
  get obduction(): boolean { return this.data.manifest.parameters?.obduction === true; }
  private constructor(readonly entry: ExperimentEntry, readonly data: ComparisonData, readonly control: ComparisonData | null, private controlIndices: number[], private fetcher: typeof fetch, readonly colourReference: MidpointColours) { const plain = fetcher; this.fetcher = (input, init) => plain(input, init); }

  static async load(entry: ExperimentEntry, baseline: GeometryReference, fetcher: typeof fetch = fetch): Promise<ExperimentData> {
    const data = await loadComparison(fetcher, entry.manifestUrl);
    const control = entry.controlUrl ? entry.controlUrl === "/data/era5_comparison/manifest.json" && "frame" in baseline ? baseline as ComparisonData : await loadComparison(fetcher, entry.controlUrl) : null;
    for (const other of [data, control].filter((v): v is ComparisonData => v !== null)) {
      if (JSON.stringify(other.manifest.grid) !== JSON.stringify(baseline.manifest.grid)) throw new Error("Experiment geometry differs from the existing globe");
    }
    const indices = data.manifest.months.map((month,i) => {
      if (!control) return -1;
      const index = control.manifest.months.indexOf(month);
      if (index < 0 || control.manifest.timestamps[index] !== data.manifest.timestamps[i]) throw new Error("Matched control month/timestamp missing");
      return index;
    });
    if ((data.manifest.historicalTransport || data.manifest.refinedBaseline) && !control) throw new Error("S02 requires the frozen baseline reference");
    const reference=(data.manifest.historicalTransport || data.manifest.refinedBaseline) ? control! : data;
    const fixed=data.manifest.fixedLayer;
    const colours:MidpointColours = fixed ? {index:0,timestamp:data.manifest.timestamps[0],p2:null,p98:null,fallback:false,population:fixed.populations.model} : await midpointColours(reference.manifest.timestamps, index => reference.frame(index, "model", true));
    return new ExperimentData(entry, data, control, indices, fetcher, colours);
  }

  async frame(index: number, layer: ExperimentLayer): Promise<NumericalField> {
    const fixed=this.data.manifest.fixedLayer;
    if(fixed){
      if(!Number.isInteger(index)||index<0||index>=61)throw new Error("Frame index out of range");
      const channel=fixed.layers.findIndex(l=>l.id===layer);if(channel<0)throw new Error("Unknown fixed-layer layer");
      const count=this.data.manifest.grid.cells.length;
      if(!this.supportNotes)this.supportNotes=this.fetcher(`${this.data.baseUrl}/${fixed.coverageFile}`).then(async r=>{
        if(!r.ok)throw new Error("Fixed-layer support unavailable");const b=await r.arrayBuffer();if(b.byteLength!==count*4)throw new Error("Support size mismatch");
        const view=new DataView(b),notes:Record<string,string>={};
        this.data.manifest.grid.cells.forEach((c,i)=>{const v=view.getFloat32(i*4,true);if(!Number.isFinite(v)){notes[c.id]="No original active temperature support; value unavailable.";return;}if(v<0||v>1)throw new Error("Invalid E3 support fraction");notes[c.id]=`Applied E3 transport support: ${(100*v).toFixed(2)}% of active footprint; unsupported circulation is unknown, with no applied model advection/exchange.`;});return Object.freeze(notes);
      });
      let values:(number|null)[];
      if(index===0&&channel>0)values=Array(count).fill(null);
      else {
        if(!this.preciseFrames.has(index)){
          const request=this.fetcher(`${this.data.baseUrl}/${this.data.manifest.frames[index].file}`).then(async r=>{if(!r.ok)throw new Error("Fixed-layer frame unavailable");const b=await r.arrayBuffer();if(b.byteLength!==count*8*8)throw new Error("Fixed-layer frame size mismatch");return b;});
          this.preciseFrames.set(index,request);while(this.preciseFrames.size>3)this.preciseFrames.delete(this.preciseFrames.keys().next().value!);request.catch(()=>this.preciseFrames.delete(index));
        }
        const view=new DataView(await this.preciseFrames.get(index)!);
        values=Array.from({length:count},(_,i)=>{const v=view.getFloat64((channel*count+i)*8,true);if(index===0&&Number.isFinite(v)&&v!==0)throw new Error("Nonzero V02 initialization");return Number.isFinite(v)?v:null;});
      }
      const start=index===0?null:this.data.manifest.timestamps[index-1],end=this.data.manifest.timestamps[index];
      return validateField({gridId:this.data.manifest.grid.id,name:fixed.layers[channel].name,units:fixed.layers[channel].units,valuePrecision:"float64",colorScale:"diverging",values,
        timestamp:end,timeLabel:index===0 ? channel===0?"Zero initialization · 1 February 1979; fixed-layer temperature anomaly":"Unavailable · zero initialization has no preceding tendency interval" : channel===0?`Completed endpoint · ${end.slice(0,10)}`:`Actual interval mean · ${start!.slice(0,10)} to ${end.slice(0,10)}`,
        description:"V02-R fixed-layer temperature anomaly over fixed late-winter H, not strictly SST. Tendencies are actual integrated cellwise contributions divided by the preceding real-calendar interval. Full-precision values are unchanged by colour saturation.",cellNotes:await this.supportNotes},this.data.manifest.grid);
    }

    if((this.blendedAdvection || this.refinedBaseline) && ["model","era5","baseline_difference","difference"].includes(layer)) {
      if(!Number.isInteger(index)||index<0||index>=this.data.manifest.frames.length)throw new Error("Frame index out of range");
      const count=this.data.manifest.grid.cells.length;
      if(!this.preciseFrames.has(index)){
        const request=this.fetcher(`${this.data.baseUrl}/precision/${String(index).padStart(4,"0")}.bin`).then(async r=>{if(!r.ok)throw new Error("Float64 anomaly frame unavailable");const buffer=await r.arrayBuffer();if(buffer.byteLength!==count*3*8)throw new Error("Float64 anomaly size mismatch");return buffer;});
        this.preciseFrames.set(index,request);while(this.preciseFrames.size>3)this.preciseFrames.delete(this.preciseFrames.keys().next().value!);request.catch(()=>this.preciseFrames.delete(index));
      }
      const view=new DataView(await this.preciseFrames.get(index)!);
      const values=Array.from({length:count},(_,i)=>{const m=view.getFloat64(i*8,true),o=view.getFloat64((count+i)*8,true),b=view.getFloat64((2*count+i)*8,true);const v=layer==="model"?m:layer==="era5"?o:layer==="difference"?m-o:m-b;return Number.isFinite(v)?v:null;});
      const month=this.data.manifest.months[index];
      return validateField({gridId:this.data.manifest.grid.id,name:layer==="model"?"Model anomaly · fixed-layer temperature":layer==="era5"?"ERA5 anomaly · surface reference":layer==="difference"?"Difference from ERA5":"Difference from baseline",units:"K",valuePrecision:"float64",colorScale:"diverging",values,timestamp:layer==="era5"?`${month}-01T00:00:00Z`:this.data.manifest.timestamps[index],timeLabel:layer==="era5"?`${month} monthly mean · surface temperature`:`${month} · ${index===0?"initialization from ERA5 surface anomaly":"interval-end model state"}`,description:"Float64 wet-footprint value; picking retains unrounded anomaly values regardless of colour saturation. Full computational states remain in the scientific NetCDF."},this.data.manifest.grid);
    }
    if(this.blendedAdvection && layer==="advection"){
      const [m,o]=await Promise.all([this.frame(index,"prognostic_advection"),this.frame(index,"historical_advection")]);
      return {...m,name:"Total blended advection tendency · weighted model + weighted historical",values:m.values.map((v,i)=>v===null||o.values[i]===null?null:v+o.values[i]!)};
    }
    if (layer === "advection" || layer === "obduction" || layer === "prognostic_advection" || layer === "historical_advection") {
      if (!this.historicalTransport || !Number.isInteger(index) || index<0 || index>=this.data.manifest.frames.length) throw new Error("S02 tendency unavailable");
      const key=`${layer}/${index}`;
      if (!this.tendencyFrames.has(key)) {
        const request=this.fetcher(`${this.data.baseUrl}/tendencies/${layer}/${String(index).padStart(4,"0")}.bin`).then(async response=>{
          if(!response.ok) throw new Error("S02 tendency asset unavailable");
          const buffer=await response.arrayBuffer();
          if(buffer.byteLength!==this.data.manifest.grid.cells.length*4) throw new Error("S02 tendency size mismatch");
          const values=Array.from(new Float32Array(buffer),v=>Number.isFinite(v)?v:null);
          if(index===0&&values.some(v=>v!==null)) throw new Error("Initialization cannot have applied transport");
          const prescribed=layer==="historical_advection" || (layer==="advection"&&this.data.manifest.parameters?.advection_source==="historical") || (layer==="obduction"&&this.data.manifest.parameters?.obduction_source==="historical");
          const alpha=this.data.manifest.parameters?.historical_advection_weight;
          const name=layer==="prognostic_advection"?`Weighted prognostic advection · weight ${1-alpha!}`:layer==="historical_advection"?`Weighted historical advection · alpha ${alpha}`:`${layer === "advection" ? "Advection" : "Obduction"} tendency · ${prescribed ? "prescribed from ERA5" : "evaluated from model"}`;
          return validateField({gridId:this.data.manifest.grid.id,name,units:"K/day",colorScale:"diverging",timestamp:this.data.manifest.timestamps[index],timeLabel:index===0 ? "Initialization · no applied monthly tendency" : `${this.data.manifest.months[index]} · ${prescribed ? "actual monthly-constant source" : "saved interval-end snapshot; baseline endpoint inflow"}`,description:"Supported wet-footprint mean; incomplete transport tiles are missing. Instantaneous prognostic snapshots are distinct from integrated process budgets.",values},this.data.manifest.grid);
        });
        this.tendencyFrames.set(key,request);
        while(this.tendencyFrames.size>6)this.tendencyFrames.delete(this.tendencyFrames.keys().next().value!);
        request.catch(()=>this.tendencyFrames.delete(key));
      }
      return this.tendencyFrames.get(key)!;
    }
    if (layer === "baseline_difference") {
      if(!this.historicalTransport||!this.control)throw new Error("Frozen baseline unavailable");
      const [model,base]=await Promise.all([this.data.frame(index,"model",true),this.control.frame(this.controlIndices[index],"model",true)]);
      return {...model,name:"Difference from baseline · experiment − Baseline SST",values:model.values.map((v,i)=>v===null||base.values[i]===null?null:v-base.values[i]!)};
    }
    if (layer === "obduction_gamma") {
      if (!this.entry.obductionGammaUrl || !this.obduction) throw new Error("Obduction coefficient unavailable");
      this.coefficient ??= this.fetcher(this.entry.obductionGammaUrl).then(async r=>{
        if (!r.ok) throw new Error("Obduction coefficient unavailable");
        const buffer=await r.arrayBuffer();
        if (buffer.byteLength!==this.data.manifest.grid.cells.length*4) throw new Error("Coefficient size mismatch");
        const values=Array.from(new Float32Array(buffer),v=>{if(Number.isFinite(v)&&v<0)throw new Error("Negative obduction damping");return Number.isFinite(v)?v:null;});
        return validateField({gridId:this.data.manifest.grid.id,name:"Equivalent obduction damping γ_obd — supported overlap only",units:"W m⁻² K⁻¹",colorScale:"sequential",description:"0.5° preview, zero-subsurface-anomaly obduction closure. Unsupported coefficient area is missing, not zero; inspect support coverage for partial tiles. Surface γ is a separate unchanged parameter.",timeLabel:"Static coefficient · not observationally validated",values},this.data.manifest.grid);
      });
      return this.coefficient;
    }
    if (layer === "coverage") {
      if (!this.entry.coverageUrl) throw new Error("Coverage unavailable");
      this.coverage ??= this.fetcher(this.entry.coverageUrl).then(async r => {
        if (!r.ok) throw new Error("Coverage unavailable");
        const buffer = await r.arrayBuffer();
        if (buffer.byteLength !== this.data.manifest.grid.cells.length*4) throw new Error("Coverage size mismatch");
        const values = Array.from(new Float32Array(buffer), v => {
          if (Number.isFinite(v) && (v<0 || v>1)) throw new Error("Invalid coverage fraction");
          return Number.isFinite(v) ? v : null;
        });
        return validateField({gridId:this.data.manifest.grid.id, name:this.obduction ? "Obduction-supported active-ocean area fraction" : "MUSCL core coverage — active-ocean area fraction",units:"fraction",colorScale:"sequential",description:this.obduction ? "0.5° preview strict complete-child obduction support. Unsupported area keeps forcing, surface damping and diffusion; zero coverage does not mean physically zero obduction." : this.entry.id.startsWith("preview_") ? "0.5° preview core, wet-footprint overlap onto the unchanged viewer tiles; unsupported circulation stays unadvected." : "Native 0.25° applied-advection core, aggregated by active ocean area to the unchanged 0.5° display cells. Partial tiles have fractions between zero and one.",timeLabel:"Static process coverage; no playback",values},this.data.manifest.grid);
      });
      return this.coverage;
    }
    if (layer === "response") {
      if (!this.control) throw new Error("Matched control unavailable");
      const [model,control] = await Promise.all([this.data.frame(index,"model"),this.control.frame(this.controlIndices[index],"model")]);
      return validateField({...model,name:`${this.obduction ? "Obduction" : "Advection"} response — model minus matched control`,description:`${this.entry.name}. Subtraction of matched monthly 0.5° model aggregates; January is the common observed initial state.`,values:model.values.map((v,i) => v === null || control.values[i] === null ? null : v-control.values[i]!)},this.data.manifest.grid);
    }
    const field = await this.data.frame(index,layer as ComparisonLayer,layer === "model");
    if(this.historicalTransport && layer==="era5")return {...field,name:"ERA5 anomaly · historical surface reference",timestamp:`${this.data.manifest.months[index]}-01T00:00:00Z`,timeLabel:`${this.data.manifest.months[index]} monthly mean · surface temperature`};
    if(this.historicalTransport && layer==="model")return {...field,name:"Model anomaly · fixed-layer temperature",timeLabel:`${this.data.manifest.months[index]} · ${index===0 ? "initialization from ERA5 surface anomaly" : "interval-end model state"}`};
    return {...field,name:layer === "depth" ? field.name : `${this.entry.name} · ${field.name}`,description:this.entry.id.startsWith("preview_") ? field.description : `${this.entry.name}. ${field.description}`};
  }
}
