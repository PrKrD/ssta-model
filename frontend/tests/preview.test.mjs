import {test} from "node:test";
import assert from "node:assert/strict";
import {loadModule} from "./load-module.mjs";
const {runPreview,validatePreview}=await loadModule("../src/data/preview.ts");
const {ComparisonData,validateComparison}=await loadModule("../src/data/comparison.ts");
const id="b".repeat(32);
const parameters={gamma_w_m2_k:10,kappa_m2_s:500,advection:true};
function manifest(){return {format:"sst-comparison-f32-v4",grid:{id:"same",cells:[{id:"a",west:0,east:.5,south:40,north:40.5}]},
  months:Array.from({length:24},(_,i)=>new Date(Date.UTC(1979,i,1)).toISOString().slice(0,7)),timestamps:Array.from({length:24},(_,i)=>new Date(Date.UTC(1979,i+1,1)).toISOString()),
  frameLabels:Array.from({length:24},(_,i)=>`Month ${i}`),frames:Array.from({length:24},(_,i)=>({file:`frames/${String(i).padStart(4,"0")}.bin`})),
  staticDepth:{file:"depth.bin"},depthDescription:"Fixed H",description:"0.5° interactive preview",populations:{sst:[-2,0,2],difference:[-1,0,1],depth:[50,100]},parameters};}
test("preview validates diffusivity, advection and damping without coercion",()=>{
  for(const bad of [NaN,Infinity,-1,5001])assert.throws(()=>validatePreview({...parameters,kappa_m2_s:bad}));
  assert.throws(()=>validatePreview({...parameters,advection:1}));
  assert.throws(()=>validatePreview({...parameters,gamma_w_m2_k:41}));
  assert.equal(validatePreview(parameters),parameters);
  assert.throws(()=>validatePreview({...parameters,obduction:true,obduction_scheme:"legacy"}));
  assert.throws(()=>validatePreview({...parameters,advection:false,obduction:"yes"}));
  assert.equal(validatePreview({...parameters,advection:false,obduction:true}).obduction,true);
});
test("completed preview uses selected parameters, 24 months, unchanged geometry and matched control",async()=>{
  let posted;
  const fetcher=async(url,options)=>{
    if(url==="/api/run"){posted=JSON.parse(options.body);return Response.json({run_id:id});}
    if(url===`/api/status/${id}`)return Response.json({mode:"preview",...parameters,status:"completed"});
    if(url===`/api/results/${id}`)return Response.json({dataset_url:`/api/results/${id}/manifest.json`});
    if(url.endsWith("manifest.json"))return Response.json(manifest());
    return new Response(new Float32Array(url.includes("/control/")?[.25,0]:[.75,0]).buffer);
  };
  const baseline=new ComparisonData(validateComparison(manifest()),fetcher);
  const preview=await runPreview(parameters,baseline,()=>{},new AbortController().signal,fetcher,async()=>{});
  assert.deepEqual(posted,{mode:"preview",...parameters});
  assert.equal(preview.data.manifest.months.length,24);
  assert.equal((await preview.frame(0,"response")).values[0],.5);
  assert.equal((await preview.frame(23,"model")).timestamp,"1981-01-01T00:00:00.000Z");
});
test("failed and mismatched preview status cannot be loaded",async()=>{
  for(const state of [{mode:"preview",...parameters,status:"failed",error:"solver failed"},{mode:"preview",...parameters,kappa_m2_s:1000,status:"completed"}]){
    const fetcher=async url=>Response.json(url==="/api/run"?{run_id:id}:state);
    const baseline=new ComparisonData(validateComparison(manifest()),fetcher);
    await assert.rejects(runPreview(parameters,baseline,()=>{},new AbortController().signal,fetcher,async()=>{}));
  }
});

test("variable Ekman requires advection, survives request/status/manifest and keeps playback months",async()=>{
  const selected={...parameters,ekman_forcing:"pc"};
  assert.equal(validatePreview({...selected,advection:false}).advection,false);
  assert.throws(()=>validatePreview({...selected,ekman_forcing:"other"}));
  let posted;
  const fetcher=async(url,options)=>{
    if(url==="/api/run"){posted=JSON.parse(options.body);return Response.json({run_id:id});}
    if(url===`/api/status/${id}`)return Response.json({mode:"preview",...selected,status:"completed"});
    if(url===`/api/results/${id}`)return Response.json({dataset_url:`/api/results/${id}/manifest.json`,name:"Preview 001 · Variable Ekman"});
    if(url.endsWith("manifest.json"))return Response.json({...manifest(),parameters:selected});
    return new Response(new Float32Array([.75,0]).buffer);
  };
  const baseline=new ComparisonData(validateComparison(manifest()),fetcher);
  const completed=await runPreview(selected,baseline,()=>{},new AbortController().signal,fetcher,async()=>{});
  assert.equal(posted.ekman_forcing,"pc");
  assert.equal(completed.entry.name,"Preview 001 · Variable Ekman");
  assert.equal(completed.data.manifest.parameters.ekman_forcing,"pc");
  assert.equal((await completed.frame(23,"model")).timestamp,"1981-01-01T00:00:00.000Z");
});

test("mean-gradient flag validates dependencies and rejects a mismatched completed status",async()=>{
 const selected={...parameters,ekman_forcing:"pc",ekman_mean_gradient:true};
 assert.equal(validatePreview(selected),selected);
 for(const bad of [{ekman_mean_gradient:1},{advection:1},{ekman_forcing:"bad"},{obduction:"yes"}])assert.throws(()=>validatePreview({...selected,...bad}));
 const fetcher=async url=>Response.json(url==="/api/run"?{run_id:id}:{mode:"preview",...selected,ekman_mean_gradient:false,status:"completed"});
 await assert.rejects(()=>runPreview(selected,{},()=>{},new AbortController().signal,fetcher,async()=>{}),/parameters differ/);
});

test("enabled mean-gradient result loads with its flag, geometry and exact calendar intact",async()=>{
 const selected={...parameters,ekman_forcing:"pc",ekman_mean_gradient:true};
 const fetcher=async(url,options)=>{
  if(url==="/api/run"){assert.equal(JSON.parse(options.body).ekman_mean_gradient,true);return Response.json({run_id:id});}
  if(url===`/api/status/${id}`)return Response.json({mode:"preview",...selected,status:"completed"});
  if(url===`/api/results/${id}`)return Response.json({dataset_url:`/api/results/${id}/manifest.json`,name:"1"});
  if(url.endsWith("manifest.json"))return Response.json({...manifest(),parameters:selected});
  return new Response(new Float32Array([.75,0]).buffer);
 };
 const baseline=new ComparisonData(validateComparison(manifest()),fetcher);
 const result=await runPreview(selected,baseline,()=>{},new AbortController().signal,fetcher,async()=>{});
 assert.equal(result.entry.name,"1");assert.equal(result.data.manifest.parameters.ekman_mean_gradient,true);
 assert.equal((await result.frame(23,"model")).timestamp,"1981-01-01T00:00:00.000Z");
});

test("new independent controls validate and completed combined request preserves every parameter",async()=>{
 const selected={...parameters,atmospheric_forcing:false,ekman_mean_gradient:true,advection:true,obduction:true,ekman_forcing:"mean",obduction_scheme:"paired",max_coupling_days:3};
 assert.equal(validatePreview(selected),selected);
 for(const bad of [{atmospheric_forcing:1},{obduction_scheme:"other"},{max_coupling_days:0},{max_coupling_days:NaN},{obduction_scheme:"legacy"}])assert.throws(()=>validatePreview({...selected,...bad}));
 assert.equal(validatePreview({...selected,advection:false}).obduction,true);
 const fetcher=async(url,options)=>{
  if(url==="/api/run"){assert.deepEqual(JSON.parse(options.body),{mode:"preview",...selected});return Response.json({run_id:id});}
  if(url===`/api/status/${id}`)return Response.json({mode:"preview",...selected,status:"completed"});
  if(url===`/api/results/${id}`)return Response.json({dataset_url:`/api/results/${id}/manifest.json`,name:"1"});
  if(url.endsWith("manifest.json"))return Response.json({...manifest(),parameters:selected});
  return new Response(new Float32Array([.75,0]).buffer);
 };
 const baseline=new ComparisonData(validateComparison(manifest()),fetcher);
 const result=await runPreview(selected,baseline,()=>{},new AbortController().signal,fetcher,async()=>{});
 assert.equal(result.data.manifest.parameters.obduction,true);assert.equal(result.entry.obductionGammaUrl,null);
});
