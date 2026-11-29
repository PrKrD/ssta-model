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
