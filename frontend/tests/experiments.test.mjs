import {test} from "node:test";
import assert from "node:assert/strict";
import {loadModule} from "./load-module.mjs";

const {ComparisonData,validateComparison}=await loadModule("../src/data/comparison.ts");
const {ExperimentData,loadCatalogue}=await loadModule("../src/data/experiments.ts");

function manifest(count=24){
  return {format:"sst-comparison-f32-v4",grid:{id:"fixed",cells:[{id:"a",west:0,east:.5,south:40,north:40.5},{id:"b",west:.5,east:1,south:40,north:40.5}]},
    months:Array.from({length:count},(_,i)=>new Date(Date.UTC(1979,i,1)).toISOString().slice(0,7)),
    timestamps:Array.from({length:count},(_,i)=>new Date(Date.UTC(1979,i+1,1)).toISOString()),
    frameLabels:Array.from({length:count},(_,i)=>`Month ${i}`),frames:Array.from({length:count},(_,i)=>({file:`frames/${String(i).padStart(4,"0")}.bin`})),
    staticDepth:{file:"depth.bin"},depthDescription:"Fixed H",populations:{sst:[-2,0,2],difference:[-1,0,1],depth:[50,100]},description:"Saved experiment"};
}
const entry={id:"pilot_b",name:"MUSCL pilot B",manifestUrl:"/api/experiments/pilot_b/manifest.json",controlUrl:"/data/era5_comparison/manifest.json",coverageUrl:"/api/experiments/pilot_b/coverage.bin"};
function buffer(values){return new Float32Array(values).buffer;}

test("obduction response and static coefficient distinguish unsupported from zero",async()=>{
  const m={...manifest(),parameters:{obduction:true},obductionGammaPopulation:[0,20]};
  const e={...entry,name:"Obduction only",manifestUrl:"/obduction/manifest.json",coverageUrl:"/obduction/coverage.bin",obductionGammaUrl:"/obduction/gamma.bin"};
  const fetcher=async url=>url.endsWith("manifest.json")?Response.json(m):new Response(buffer(url.endsWith("gamma.bin")?[0,NaN]:url.endsWith("coverage.bin")?[1,0]:url.startsWith("/obduction")?[.25,NaN,0,0]:[.5,1,0,0]));
  const baseline=new ComparisonData(validateComparison(m),fetcher);
  const data=await ExperimentData.load(e,baseline,fetcher);
  const response=await data.frame(0,"response");
  assert.equal(response.name,"Obduction response — model minus matched control");
  assert.deepEqual(response.values,[-.25,null]);assert.equal(response.colorScale,"diverging");
  const coefficient=await data.frame(0,"obduction_gamma");
  assert.deepEqual(coefficient.values,[0,null]);assert.equal(coefficient.units,"W m⁻² K⁻¹");
  assert.equal(coefficient.colorScale,"sequential");
  const support=await data.frame(0,"coverage");assert.match(support.name,/Obduction-supported/);assert.deepEqual(support.values,[1,0]);
});

test("completed experiment retains its actual 24-month timeline and uses matched control values",async()=>{
  const calls=[];
  const fetcher=async function(url){
    assert.equal(this,undefined,"native fetch must not receive a class instance");calls.push(url);
    if(url.endsWith("manifest.json"))return new Response(JSON.stringify(manifest()));
    if(url.endsWith("coverage.bin"))return new Response(buffer([0,.75]));
    return new Response(buffer([3,NaN,2,NaN]));
  };
  const baseline=new ComparisonData(validateComparison(manifest(574)),async()=>new Response(buffer([1,NaN,2,NaN])));
  const data=await ExperimentData.load(entry,baseline,fetcher);
  assert.equal(data.data.manifest.months.length,24);
  assert.equal(data.data.manifest.months.at(-1),"1980-12");
  assert.deepEqual((await data.frame(23,"response")).values,[2,null]);
  assert.deepEqual((await data.frame(0,"coverage")).values,[0,.75]);
  assert.equal((await data.frame(0,"coverage")).units,"fraction");
  assert.equal((await data.frame(0,"depth").catch(()=>null)),null,"malformed static H is rejected");
  assert(calls.includes("/api/experiments/pilot_b/frames/0023.bin"));
  await assert.rejects(()=>data.frame(24,"model"),/out of range/);
});

test("shifted globe geometry and missing matched control months are rejected",async()=>{
  const baseline=new ComparisonData(validateComparison(manifest()),fetch);
  const shifted=manifest();shifted.grid.cells[0].west=1;shifted.grid.cells[0].east=1.5;
  await assert.rejects(()=>ExperimentData.load(entry,baseline,async()=>new Response(JSON.stringify(shifted))),/geometry/);
  const shortControl=new ComparisonData(validateComparison(manifest(1)),fetch);
  await assert.rejects(()=>ExperimentData.load(entry,shortControl,async()=>new Response(JSON.stringify(manifest()))),/month/);
});

test("invalid catalogue and coverage fractions fail visibly",async()=>{
  await assert.rejects(()=>loadCatalogue(async()=>new Response(JSON.stringify({experiments:[{...entry,id:"../escape"}],responsePopulation:[0,1]}))),/catalogue/);
  const baseline=new ComparisonData(validateComparison(manifest()),fetch);
  const data=await ExperimentData.load(entry,baseline,async url=>new Response(url.endsWith("manifest.json")?JSON.stringify(manifest()):buffer(url.endsWith("coverage.bin")?[0,2]:[0,1,0,0])));
  await assert.rejects(()=>data.frame(0,"coverage"),/coverage fraction/);
});

test("paint-drop collection keeps ordered regional assets and rejects unsafe or duplicate members",async()=>{
  const datasets=["atlantic","north_pacific","south_atlantic","southern_indian"].map((region,i)=>({
    id:`${region}_paint`,name:["Atlantic","North Pacific","South Atlantic","Southern Indian"][i],
    kind:"paint-drop",pinned:true,manifestUrl:`/api/experiments/${region}_paint/manifest.json`,controlUrl:null,coverageUrl:null
  }));
  const group={id:"paint_drops",name:"📌 Paint Drops",kind:"paint-drop-collection",pinned:true,datasets};
  const load=groups=>loadCatalogue(async()=>Response.json({experiments:groups,responsePopulation:null}));
  assert.deepEqual((await load([group])).experiments,[group]);
  for(const children of [[],[datasets[0],datasets[0]],[{...datasets[0],manifestUrl:"/other/manifest.json"}],[{...datasets[0],pinned:false}],[{...datasets[0],kind:"paint-drop-collection"}]]) {
    await assert.rejects(()=>load([{...group,datasets:children}]),/catalogue/);
  }
  await assert.rejects(()=>load([group,datasets[0]]),/catalogue/);
});

test("protected baseline uses ordinary diverging SST playback across all 61 real monthly states",async()=>{
 const e={id:"baseline_sst",name:"📌 Baseline SST",kind:"sst",pinned:true,available:true,manifestUrl:"/api/experiments/baseline_sst/manifest.json",controlUrl:null,coverageUrl:null};
 const catalogue=await loadCatalogue(async()=>Response.json({experiments:[e],responsePopulation:null}));
 assert.deepEqual(catalogue.experiments,[e]);
 const calls=[];
 const fetcher=async url=>{calls.push(url);return url.endsWith("manifest.json")?Response.json(manifest(61)):new Response(buffer([-.75,1.25,0,0]));};
 const result=await ExperimentData.load(e,{manifest:{grid:manifest().grid}},fetcher);
 assert.equal(result.data.manifest.months.length,61);
 assert.equal(result.data.manifest.months[0],"1979-01");assert.equal(result.data.manifest.months[60],"1984-01");
 const final=await result.frame(60,"model");assert.equal(final.timestamp,"1984-02-01T00:00:00.000Z");
 assert.equal(final.colorScale,"diverging");assert.deepEqual(final.values,[-.75,1.25]);
 assert.deepEqual(result.colourReference.population,[-.75,1.25]);
 assert(calls.includes("/api/experiments/baseline_sst/frames/0060.bin"));
 await assert.rejects(()=>result.frame(61,"model"),/out of range/);
});

test("S02 six layers retain dates, prescribed/model labels, fixed scales and missing initialization",async()=>{
  const base=manifest(61);
  const stage={...base,parameters:{advection_source:"historical",obduction_source:"model"},historicalTransport:{format:"s02-layers-v1",populations:{anomaly:[-.5,-.5,.5,.5],difference:[-2,-2,2,2],advection:[-.1,-.1,.1,.1],obduction:[-.02,-.02,.02,.02]}}};
  const e={id:"s02_a",name:"S02-A",manifestUrl:"/api/experiments/s02_a/manifest.json",controlUrl:"/api/experiments/baseline_sst/manifest.json",coverageUrl:null};
  const fetcher=async url=>{
    if(url.endsWith("manifest.json"))return Response.json(url.includes("s02_a")?stage:base);
    if(url.includes("tendencies/"))return new Response(buffer(url.endsWith("0000.bin")?[NaN,NaN]:[4,NaN]));
    return new Response(buffer(url.includes("baseline_sst")?[.5,1,2,3]:[3,NaN,2,NaN]));
  };
  const data=await ExperimentData.load(e,{manifest:{grid:base.grid}},fetcher);
  assert(data.historicalTransport);
  assert.deepEqual(data.population("model"),stage.historicalTransport.populations.anomaly);
  assert.deepEqual(data.population("era5"),data.population("model"));
  assert.deepEqual(data.population("baseline_difference"),data.population("difference"));
  assert.deepEqual((await data.frame(60,"model")).values,[3,null]);
  assert.match((await data.frame(0,"model")).timeLabel,/initialization from ERA5/);
  assert.deepEqual((await data.frame(60,"baseline_difference")).values,[2.5,null]);
  assert.deepEqual((await data.frame(60,"difference")).values,[1,null]);
  const era=await data.frame(1,"era5");assert.equal(era.timestamp,"1979-02-01T00:00:00Z");assert.match(era.timeLabel,/monthly mean/);
  const initial=await data.frame(0,"advection");assert.deepEqual(initial.values,[null,null]);assert.match(initial.timeLabel,/no applied/);
  const a=await data.frame(1,"advection");assert.equal(a.units,"K/day");assert.match(a.name,/prescribed from ERA5/);assert.equal(a.timestamp,base.timestamps[1]);assert.deepEqual(a.values,[4,null]);
  assert.match((await data.frame(1,"obduction")).name,/evaluated from model/);
  const invalid=structuredClone(stage);invalid.historicalTransport.populations.anomaly=[-1,0,1];assert.throws(()=>validateComparison(invalid),/fixed S02/);
});

test("S04 eight layers sum weighted components and retain float64 picking values",async()=>{
  const base=manifest(61),pop={anomaly:[-.5,-.5,.5,.5],difference:[-2,-2,2,2],advection:[-.1,-.1,.1,.1],obduction:[-.02,-.02,.02,.02]};
  const stage={...base,parameters:{advection_source:"blended",obduction_source:"model",historical_advection_weight:.25,prognostic_advection_weight:.75},historicalTransport:{format:"s04-layers-v1",precision:"float64-triplet",populations:pop}};
  const e={id:"s04_b",name:"S04-B",manifestUrl:"/api/experiments/s04_b/manifest.json",controlUrl:"/api/experiments/baseline_sst/manifest.json",coverageUrl:null};
  const precise=1.2345678901234567;
  const fetcher=async url=>{
    if(url.endsWith("manifest.json"))return Response.json(url.includes("s04_b")?stage:base);
    if(url.includes("precision/"))return new Response(new Float64Array([precise,NaN,.25,NaN,.125,NaN]).buffer);
    if(url.includes("tendencies/"))return new Response(buffer(url.endsWith("0000.bin")?[NaN,NaN]:url.includes("/prognostic_advection/")?[1.5,NaN]:[-.25,NaN]));
    return new Response(buffer([.1,NaN,.2,NaN]));
  };
  const data=await ExperimentData.load(e,{manifest:{grid:base.grid}},fetcher);
  assert.equal(data.layerOptions().length,8);
  const m=await data.frame(60,"model");assert.equal(m.values[0],precise);assert.equal(m.valuePrecision,"float64");
  assert.equal((await data.frame(60,"baseline_difference")).values[0],precise-.125);
  assert.equal((await data.frame(60,"difference")).values[0],precise-.25);
  const p=await data.frame(60,"prognostic_advection"),h=await data.frame(60,"historical_advection"),total=await data.frame(60,"advection");
  assert.deepEqual(p.values,[1.5,null]);assert.deepEqual(h.values,[-.25,null]);assert.deepEqual(total.values,[p.values[0]+h.values[0],null]);assert.equal(total.units,"K/day");
  assert.deepEqual((await data.frame(0,"advection")).values,[null,null]);
  assert.deepEqual(data.population("historical_advection"),data.population("advection"));
  const bad=structuredClone(stage);bad.parameters.prognostic_advection_weight=.7;assert.throws(()=>validateComparison(bad),/configuration/);
});

test("N03 reuses four precise comparison layers, final state and frozen reference",async()=>{
  const m=manifest(61);m.parameters={max_coupling_days:3,ekman_forcing:"mean",obduction_scheme:"paired"};
  m.refinedBaseline={format:"n03-layers-v1",precision:"float64-triplet",populations:{anomaly:[-2,-2,2,2],difference:[-3,-3,3,3]}};
  const ref=manifest(61);const e={...entry,id:"n03_refined_baseline",name:"N03",manifestUrl:"/api/experiments/n03_refined_baseline/manifest.json",controlUrl:"/api/experiments/baseline_sst/manifest.json"};
  const exact=1.00000000012345;
  const fetcher=async url=>String(url).endsWith("manifest.json")?new Response(JSON.stringify(String(url).includes("n03_refined")?m:ref)):String(url).includes("precision")?new Response(new Float64Array([exact,NaN,.5,NaN,.75,NaN]).buffer):new Response(buffer([1,NaN,.5,NaN]));
  const data=await ExperimentData.load(e,{manifest:{grid:m.grid}},fetcher);
  assert.deepEqual(data.layerOptions().map(([id])=>id),["model","era5","baseline_difference","difference"]);
  assert.equal(data.historicalTransport,true,"compatible timeline path is reused");
  assert.equal(data.blendedAdvection,false);
  for(const [layer,value] of [["model",exact],["era5",.5],["baseline_difference",exact-.75],["difference",exact-.5]]){
    const field=await data.frame(60,layer);assert.equal(field.values[0],value);assert.equal(field.values[1],null);assert.equal(field.valuePrecision,"float64");assert.equal(field.units,"K");
  }
  assert.deepEqual(data.population("model"),m.refinedBaseline.populations.anomaly);
  assert.deepEqual(data.population("difference"),m.refinedBaseline.populations.difference);
  assert.deepEqual(data.population("baseline_difference"),data.population("difference"));
  const invalid=structuredClone(m);invalid.refinedBaseline.precision="float32";assert.throws(()=>validateComparison(invalid),/N03/);
  const short=structuredClone(m);short.refinedBaseline.populations.difference=[-1,1];assert.throws(()=>validateComparison(short),/N03/);
});
