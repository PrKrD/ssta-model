import { midpointIndex } from "./midpointColours";
import { validateField, validateGrid, timestamp, type GridGeometry, type NumericalField } from "./field";
import type { ExperimentEntry, GeometryReference } from "./experiments";

export interface PaintDropManifest {
  format: "sst-paint-drop-f32-v1" | "sst-paint-drop-f32-v2";
  name: string; description: string; grid: GridGeometry;
  timestamps: string[]; elapsedDays: number[]; frameLabels: string[];
  frames: {file:string;sha256:string}[];
  colorScale: {type:"sequential";minimum:0;maximum:1};
  colourReference?: {index:number;timestamp:string;true_midpoint:string;p2:number|null;p98:number|null;policy:string};
  metadata: {initial_square:{cell_centres_lat_lon?:[number,number][];bounds_degrees:{south:number;north:number;west:number;east:number}};circulation:string};
  parameters?: undefined;
}
export function validatePaintDrop(input: unknown, reference: GeometryReference): PaintDropManifest {
  const m=input as PaintDropManifest;
  if(!["sst-paint-drop-f32-v1","sst-paint-drop-f32-v2"].includes(m?.format) || !m.name?.trim() || !m.description?.trim())throw new Error("Invalid paint-drop manifest");
  const grid=validateGrid(m.grid);
  if(JSON.stringify(grid)!==JSON.stringify(reference.manifest.grid))throw new Error("Paint-drop geometry differs from the existing globe");
  const duration=m.format==="sst-paint-drop-f32-v2"?1826:90;
  const days=[...Array.from({length:Math.ceil(duration/7)},(_,i)=>i*7),duration];
  if(!Array.isArray(m.timestamps)||!Array.isArray(m.elapsedDays)||!Array.isArray(m.frames)||!Array.isArray(m.frameLabels)||[m.timestamps,m.elapsedDays,m.frames,m.frameLabels].some(a=>a.length!==days.length))throw new Error("Paint drop requires initial, weekly and exact final snapshots");
  const times=m.timestamps.map(timestamp), start=Date.UTC(1979,1,1);
  for(let i=0;i<days.length;i++){
    if(m.elapsedDays[i]!==days[i] || Date.parse(times[i])!==start+days[i]*86400000 || m.frames[i]?.file!==`frames/${String(i).padStart(4,"0")}.bin` || !/^[a-f0-9]{64}$/.test(m.frames[i]?.sha256) || typeof m.frameLabels[i]!=="string" || !m.frameLabels[i].trim())throw new Error("Invalid paint-drop chronological snapshot/frame labels");
  }
  if(m.colorScale?.type!=="sequential"||m.colorScale.minimum!==0||m.colorScale.maximum!==1)throw new Error("Paint-drop colours must remain fixed at 0–1 K");
  const b=m.metadata?.initial_square?.bounds_degrees;
  if(!b||!Object.values(b).every(Number.isFinite)||b.north-b.south!==4||b.east-b.west!==4||!m.metadata.circulation?.trim())throw new Error("Missing paint-drop patch/circulation metadata");
  const cells=m.metadata.initial_square.cell_centres_lat_lon;
  if(cells!==undefined&&(!Array.isArray(cells)||!cells.length||cells.some(c=>!Array.isArray(c)||c.length!==2||!c.every(Number.isFinite))))throw new Error("Invalid initial wet-cell coordinates");
  if(m.format==="sst-paint-drop-f32-v2"){
    const ref=m.colourReference,index=midpointIndex(times);
    if(!ref||ref.index!==index||Date.parse(ref.timestamp)!==Date.parse(times[index])||![ref.p2,ref.p98].every(v=>v===null||Number.isFinite(v))||!ref.policy?.trim())throw new Error("Missing or invalid paint-drop midpoint colour provenance");
  }
  return {...m,grid,timestamps:times};
}
export class PaintDropData {
  readonly obduction=false;
  get metadataLabel():string {
    const m=this.data.manifest,initial=m.metadata.initial_square,window=initial.bounds_degrees;
    const cells=initial.cell_centres_lat_lon;
    const origin=(window.west+window.east)/2;
    const longitudes=cells?.map(c=>origin+(c[1]-origin+180)%360-180);
    const b=cells?.length&&longitudes ? {south:Math.min(...cells.map(c=>c[0]))-.25,north:Math.max(...cells.map(c=>c[0]))+.25,west:Math.min(...longitudes)-.25,east:Math.max(...longitudes)+.25} : window;
    const latitude=(v:number)=>`${Math.abs(v)}°${v<0?"S":"N"}`;
    const longitude=(v:number)=>`${Math.abs(v)}°${v<0?"W":"E"}`;
    return `${m.metadata.circulation} · initial square ${latitude(b.south)}–${latitude(b.north)}, ${longitude(b.west)}–${longitude(b.east)} · ${m.elapsedDays[m.elapsedDays.length-1]} elapsed days · zero incoming anomaly`;
  }
  readonly data: {manifest:PaintDropManifest;population:()=>readonly number[]};
  private cache=new Map<number,Promise<NumericalField>>();
  private constructor(readonly entry:ExperimentEntry, manifest:PaintDropManifest,private fetcher:typeof fetch){this.data={manifest,population:()=>[0,1]};}
  static async load(entry:ExperimentEntry, reference:GeometryReference, fetcher:typeof fetch=fetch):Promise<PaintDropData>{
    if(entry.available===false)throw new Error(entry.error??"Pinned paint-drop assets missing; run python experiments/run_atlantic_paint_drop.py");
    const response=await fetcher(entry.manifestUrl,{cache:"no-cache"});
    if(!response.ok)throw new Error("Pinned paint-drop assets missing or damaged; verify or regenerate the protected experiment");
    return new PaintDropData(entry,validatePaintDrop(await response.json(),reference),(input,init)=>fetcher(input,init));
  }
  async frame(index:number,_layer:"model"="model"):Promise<NumericalField>{
    const m=this.data.manifest;
    if(!Number.isInteger(index)||index<0||index>=m.frames.length)throw new Error("Paint-drop snapshot index out of range");
    if(!this.cache.has(index)){
      this.cache.set(index,(async()=>{
        const response=await this.fetcher(this.entry.manifestUrl.replace(/manifest\.json$/,m.frames[index].file));
        if(!response.ok)throw new Error("Paint-drop snapshot unavailable");
        const buffer=await response.arrayBuffer();
        if(buffer.byteLength!==m.grid.cells.length*4)throw new Error("Paint-drop binary size mismatch");
        const digest=Array.from(new Uint8Array(await crypto.subtle.digest("SHA-256",buffer)),b=>b.toString(16).padStart(2,"0")).join("");
        if(digest!==m.frames[index].sha256)throw new Error("Paint-drop snapshot hash mismatch");
        const view=new DataView(buffer),values=Array.from({length:m.grid.cells.length},(_,i)=>{const v=view.getFloat32(i*4,true);if(Number.isFinite(v)&&(v < -2e-11 || v>1+2e-11))throw new Error("Paint-drop anomaly outside initial envelope");return Number.isFinite(v)?v:null;});
        return validateField({gridId:m.grid.id,name:`${this.entry.name} · Synthetic anomaly`,description:m.description,units:"K",colorScale:"sequential",timestamp:m.timestamps[index],timeLabel:m.frameLabels[index],values},m.grid);
      })().catch(error=>{this.cache.delete(index);throw error;}));
      while(this.cache.size>3)this.cache.delete(this.cache.keys().next().value!);
    }
    return this.cache.get(index)!;
  }
}
