import type { NumericalField } from "./field";
import { quantile, sortedValues } from "../globe/ColorScale";

/** Earliest snapshot wins a distance tie. Use elapsed time, never array midpoint. */
export function midpointIndex(timestamps:readonly string[]):number {
  const times=timestamps.map(Date.parse);
  if(!times.length||times.some((t,i)=>!Number.isFinite(t)||(i>0&&t<=times[i-1])))throw new Error("Invalid colour-reference timeline");
  const midpoint=times[0]+(times[times.length-1]-times[0])/2;
  return times.reduce((best,time,i)=>Math.abs(time-midpoint)<Math.abs(times[best]-midpoint)?i:best,0);
}
export interface MidpointColours {index:number;timestamp:string;p2:number|null;p98:number|null;fallback:boolean;population:readonly number[]}
export async function midpointColours(timestamps:readonly string[],loadModel:(index:number)=>Promise<NumericalField>):Promise<MidpointColours>{
  const index=midpointIndex(timestamps),field=await loadModel(index),finite=sortedValues(field.values);
  const lower=quantile(finite,2),upper=quantile(finite,98);
  const tolerance=32*Number.EPSILON*Math.max(1,Math.abs(lower??0),Math.abs(upper??0));
  const fallback=lower===undefined||upper===undefined||upper-lower<=tolerance;
  // Display-only brackets; no simulated values are changed or filled. A 1 K
  // floor avoids zero-width signed scales. Diverging resolution preserves zero.
  const extent=Math.max(1,Math.abs(finite[0]??0),Math.abs(finite[finite.length-1]??0));
  return {index,timestamp:timestamps[index],p2:lower??null,p98:upper??null,fallback,population:fallback?[-extent,-extent,extent,extent]:finite};
}
