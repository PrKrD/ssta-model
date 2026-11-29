import {test} from "node:test";
import assert from "node:assert/strict";
import {loadModule} from "./load-module.mjs";
const {midpointIndex,midpointColours}=await loadModule("../src/data/midpointColours.ts");
const {resolveScale}=await loadModule("../src/globe/ColorScale.ts");
const dates=[1,3,9,10,20].map(day=>`2000-01-${String(day).padStart(2,"0")}T00:00:00Z`);
test("colour reference uses elapsed temporal midpoint, with deterministic earlier ties",()=>{
 assert.equal(midpointIndex(dates),3);assert.equal(midpointIndex(dates.slice(0,2)),0);
 for(const times of [[],["invalid"],dates.toReversed()])assert.throws(()=>midpointIndex(times));
});
test("only finite midpoint model values define p2/p98 and fixed playback population",async()=>{
 const calls=[],values=[...Array.from({length:100},(_,i)=>i),null,NaN,Infinity];
 const ref=await midpointColours(dates,async index=>{calls.push(index);return {values};});
 assert.deepEqual(calls,[3]);assert.equal(ref.timestamp,dates[3]);assert.equal(ref.p2,1.98);assert.equal(ref.p98,97.02);assert.equal(ref.fallback,false);
 const scale=resolveScale("diverging",ref.population,{lower:2,upper:98});assert.equal(scale.maximum,97.02);assert.equal(scale.minimum,-97.02);
 assert.equal(values.length,103);assert.deepEqual(resolveScale("diverging",ref.population,{lower:2,upper:98}),scale);
});
test("degenerate, nearly constant and missing references have finite nonzero zero-centred fallback",async()=>{
 for(const values of [[0,0],[5,5],[1,1+Number.EPSILON],[null,NaN,Infinity]]){
   const saved=[...values],ref=await midpointColours(dates,async()=>({values}));assert.equal(ref.fallback,true);
   const scale=resolveScale("diverging",ref.population,{lower:2,upper:98});assert.ok(Number.isFinite(scale.maximum)&&scale.maximum>0);assert.equal(scale.minimum,-scale.maximum);assert.deepEqual(values,saved);
 }
});
test("Reset restores p2–p98 on the retained midpoint population rather than initialization",async()=>{
 const {LayerControls}=await loadModule("../src/ui/LayerControls.ts");
 const ref=await midpointColours(dates,async()=>({values:[-2,-1,1,2]}));
 const lower={value:"10",max:"89"},upper={value:"90",min:"11"},select=new EventTarget();let resolved;
 select.addEventListener("change",()=>{resolved=resolveScale("diverging",ref.population,{lower:Number(lower.value),upper:Number(upper.value)});});
 LayerControls.prototype.resetRange.call({element:{querySelectorAll:()=>[lower,upper],querySelector:()=>select}});
 assert.equal(lower.value,"2");assert.equal(upper.value,"98");assert.equal(resolved.maximum,1.94);assert.equal(resolved.minimum,-1.94);
 assert.deepEqual(ref.population,[-2,-1,1,2]);
});
