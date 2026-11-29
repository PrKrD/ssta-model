import {test} from "node:test";
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {loadModule} from "./load-module.mjs";
const {validatePaintDrop,PaintDropData}=await loadModule("../src/data/paintDrop.ts");
const grid={id:"fixed",cells:[{id:"a",west:0,east:.5,south:40,north:40.5},{id:"b",west:.5,east:1,south:40,north:40.5}]};
const reference={manifest:{grid}},days=[...Array.from({length:13},(_,i)=>i*7),90];
const binary=new Float32Array([0,NaN]).buffer,sha=createHash("sha256").update(new Uint8Array(binary)).digest("hex");
const entry={id:"atlantic_paint_mean",name:"Pinned mean",manifestUrl:"/api/experiments/atlantic_paint_mean/manifest.json",controlUrl:null,coverageUrl:null,kind:"paint-drop",pinned:true};
function manifest(){return {format:"sst-paint-drop-f32-v1",name:"Synthetic tracer",description:"Synthetic initial anomaly · horizontal advection only",grid,elapsedDays:days,
 timestamps:days.map(d=>new Date(Date.UTC(1979,1,1)+d*86400000).toISOString()),frameLabels:days.map(d=>`Day ${d} · actual UTC snapshot`),frames:days.map((_,i)=>({file:`frames/${String(i).padStart(4,"0")}.bin`,sha256:sha})),colorScale:{type:"sequential",minimum:0,maximum:1},metadata:{initial_square:{bounds_degrees:{south:38,north:42,west:-42,east:-38}},circulation:"fixed mean"}};}
test("paint drop has exact elapsed calendar timeline, immutable 0–1 K scale and compatible geometry",()=>{
 const m=validatePaintDrop(manifest(),reference);assert.equal(m.timestamps[13],"1979-05-02T00:00:00.000Z");assert.equal(m.frames.length,14);assert.equal(m.elapsedDays[12],84);
 for(const changed of [{...manifest(),timestamps:manifest().timestamps.toReversed()},{...manifest(),elapsedDays:[0,1]},{...manifest(),frames:manifest().frames.slice(1)},{...manifest(),colorScale:{type:"sequential",minimum:0,maximum:.5}},{...manifest(),grid:{...grid,id:"other"}}])assert.throws(()=>validatePaintDrop(changed,reference));
});
test("paint-drop frames validate size and hashes, keep zero distinct from missing and support final snapshot",async()=>{
 const data=await PaintDropData.load(entry,reference,async url=>url.endsWith("manifest.json")?Response.json(manifest()):new Response(binary));
 for(const i of [0,13]){const frame=await data.frame(i);assert.deepEqual(frame.values,[0,null]);assert.equal(frame.units,"K");assert.equal(frame.colorScale,"sequential");}
 assert.deepEqual(data.data.population(),[0,1]);await assert.rejects(data.frame(14),/index/);
 for(const broken of [new Float32Array([0]).buffer,new Float32Array([1,NaN]).buffer]){const bad=await PaintDropData.load(entry,reference,async url=>url.endsWith("manifest.json")?Response.json(manifest()):new Response(broken));await assert.rejects(bad.frame(0),/size|hash/);}
 await assert.rejects(PaintDropData.load({...entry,available:false,error:"Pinned assets missing"},reference),/missing/);
});
test("five-year v2 paint drop keeps 262 exact weekly/remainder snapshots and midpoint provenance",()=>{
 const days=[...Array.from({length:261},(_,i)=>i*7),1826],m=manifest();
 m.format="sst-paint-drop-f32-v2";m.elapsedDays=days;m.timestamps=days.map(d=>new Date(Date.UTC(1979,1,1)+d*86400000).toISOString());m.frameLabels=days.map(d=>`Day ${d}`);m.frames=days.map((_,i)=>({file:`frames/${String(i).padStart(4,"0")}.bin`,sha256:sha}));
 m.colourReference={index:130,timestamp:m.timestamps[130],true_midpoint:new Date(Date.UTC(1979,1,1)+913*86400000).toISOString(),p2:0,p98:0,policy:"Sparse anomaly: fixed 0–1 K"};
 const valid=validatePaintDrop(m,reference);assert.equal(valid.frames.length,262);assert.equal(valid.timestamps[261],"1984-02-01T00:00:00.000Z");assert.equal(valid.elapsedDays[260],1820);
 assert.throws(()=>validatePaintDrop({...m,colourReference:{...m.colourReference,index:0}},reference));
 assert.throws(()=>validatePaintDrop({...m,timestamps:[...m.timestamps.slice(0,-1),"1984-01-31T00:00:00Z"]},reference));
});
test("regional paint metadata distinguishes southern latitudes and eastern longitudes without changing fixed colours",async()=>{
 const m=manifest();m.metadata.initial_square.bounds_degrees={south:-47,north:-43,west:83,east:87};
 const data=await PaintDropData.load({...entry,id:"southern_indian_paint",name:"📌 Southern Indian Paint Drop"},reference,async()=>Response.json(m));
 assert.match(data.metadataLabel,/47°S–43°S/);assert.match(data.metadataLabel,/83°E–87°E/);
 assert.deepEqual(data.data.population(),[0,1]);assert.equal(data.data.manifest.colorScale.maximum,1);
});
test("exact source parent footprints are shown without rewriting nominal selection metadata",async()=>{
 const m=manifest();m.metadata.initial_square.bounds_degrees={south:-47,north:-43,west:83,east:87};
 m.metadata.initial_square.cell_centres_lat_lon=Array.from({length:64},(_,i)=>[-46.625+Math.floor(i/8)*.5,83.125+(i%8)*.5]);
 const data=await PaintDropData.load(entry,reference,async()=>Response.json(m));
 assert.match(data.metadataLabel,/46.875°S–42.875°S/);assert.match(data.metadataLabel,/82.875°E–86.875°E/);
 assert.equal(data.data.manifest.metadata.initial_square.bounds_degrees.south,-47);
});
