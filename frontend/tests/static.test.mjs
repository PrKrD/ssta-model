import {test} from "node:test";
import assert from "node:assert/strict";
import {readFile} from "node:fs/promises";
import {loadModule} from "./load-module.mjs";
const {loadStatic,validateStatic,StaticData}=await loadModule("../src/data/static.ts");
const grid={id:"fixed",cells:[{id:"a",west:0,east:.5,south:40,north:40.5},{id:"b",west:.5,east:1,south:40,north:40.5}]};
const definition={id:"obduction_gamma",name:"Candidate damping",units:"W m⁻² K⁻¹",colorScale:"sequential",description:"Preview 0.5° supported closure; zero differs from unavailable",file:"obduction_gamma.bin",population:[0,100]};
const manifest={format:"sst-static-f32-v1",grid,fields:[definition],description:"Fixed inputs"};
test("Static loads without any historical/monthly request, preserves zero and missing",async()=>{
  const calls=[];
  const data=await loadStatic(async url=>{calls.push(url);return url.endsWith("manifest.json")?Response.json(manifest):new Response(new Float32Array([0,NaN]).buffer);});
  const f=await data.frame("obduction_gamma");assert.deepEqual(f.values,[0,null]);assert.equal(f.timestamp,undefined);assert.equal(f.units,"W m⁻² K⁻¹");assert.match(f.timeLabel,/no simulation date/);
  await data.frame("obduction_gamma");assert.deepEqual(calls,["/data/static/manifest.json","/data/static/obduction_gamma.bin"]);
});
test("Static boundary validation rejects paths, invalid support, sizes and duplicate fields",async()=>{
  assert.throws(()=>validateStatic({...manifest,fields:[{...definition,file:"../secret.bin"}]}));
  assert.throws(()=>validateStatic({...manifest,fields:[definition,definition]}));
  const d=new StaticData(validateStatic({...manifest,fields:[{...definition,units:"fraction"}]}),async()=>new Response(new Float32Array([0,1.1]).buffer));await assert.rejects(d.frame("obduction_gamma"),/fraction/);
  const short=new StaticData(validateStatic(manifest),async()=>new Response(new Float32Array([0]).buffer));await assert.rejects(short.frame("obduction_gamma"),/size/);
});
test("Static is initial mode, hides playback, and retains future playback setup",async()=>{
  const html=await readFile(new URL("../index.html",import.meta.url),"utf8"),main=await readFile(new URL("../src/main.ts",import.meta.url),"utf8");
  assert.match(html,/<option value="static">📌 Static<\/option>/);assert.doesNotMatch(html,/value="baseline"/);
  assert.match(main,/experimentId\s*=\s*"static"/);assert.match(main,/hidden\s*=\s*isStatic\(\)/);assert.match(main,/if\s*\(isStatic\(\)\)\s*return/);assert.match(main,/new PlaybackController/);assert.doesNotMatch(main,/loadComparison|era5_comparison/);
});
test("Static presentation hides redundant source core and preserves source metadata and values",async()=>{
  const fields=[{...definition,id:"velocity_support",file:"velocity_support.bin",name:"Mean velocity availability · native 0.25°",description:"Native 0.25° supported area"},{...definition,id:"native_core",file:"native_core.bin"}];
  const original=JSON.stringify(fields),data=new StaticData(validateStatic({...manifest,fields}),async()=>new Response(new Float32Array([0,NaN]).buffer));
  assert.deepEqual(data.visibleFields().map(f=>f.id),["velocity_support"]);
  assert.doesNotMatch(JSON.stringify(data.visibleFields()),/0\.25/);
  const f=await data.frame("velocity_support");assert.deepEqual(f.values,[0,null]);assert.match(f.description,/Source-derived diagnostic displayed on the 0.5° viewer grid/);
  assert.equal(JSON.stringify(fields),original);
});

test("Static equation notation is display-only and preserves scientific source metadata", async()=>{
  const field={...definition,description:"Gamma=rho cp H lambda; unavailable support is missing"};
  const original=JSON.stringify(field);
  const data=new StaticData(validateStatic({...manifest,fields:[field]}),async()=>new Response(new Float32Array([0,NaN]).buffer));
  const displayed=await data.frame(field.id);
  assert.match(displayed.description,/Γ_obd = ρₒcₒ H λ_obd/);
  assert.deepEqual(displayed.values,[0,null]);
  assert.equal(JSON.stringify(field),original);
});

test("protected audit summaries use the generic static loader with no monthly timestamp",async()=>{
 const {loadStatic}=await loadModule("../src/data/static.ts");
 const m={format:"sst-static-f32-v1",grid:{id:"audit",cells:[{id:"a",west:0,east:.5,south:40,north:40.5}]},description:"S03 audit",timeLabel:"Static five-year summary · no monthly playback",fields:[{id:"historical_mean",name:"Historical mean",units:"K/day",colorScale:"diverging",description:"Supported overlap",file:"historical_mean.bin",population:[-1,1]}]};
 const calls=[];const data=await loadStatic(async url=>{calls.push(url);return url.endsWith("manifest.json")?Response.json(m):new Response(new Float32Array([.125]).buffer);},"/api/experiments/s03_audit/manifest.json");
 const field=await data.frame("historical_mean");assert.equal(field.timestamp,undefined);assert.match(field.timeLabel,/no monthly playback/);assert.equal(field.values[0],.125);assert(calls.includes("/api/experiments/s03_audit/historical_mean.bin"));
});
