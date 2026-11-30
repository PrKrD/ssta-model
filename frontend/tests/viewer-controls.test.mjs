import {test} from "node:test";
import assert from "node:assert/strict";
import {readFile} from "node:fs/promises";
import {loadModule} from "./load-module.mjs";
const {DampingControls}=await loadModule("../src/ui/DampingControls.ts");
class Control extends EventTarget {value="";valueAsNumber=16;disabled=false;hidden=false;checked=false;textContent="";}
const toggles=["#atmospheric-forcing","#ekman-mean-gradient","#preview-advection","#variable-ekman","#preview-obduction"];
function panel(){
 const nodes=new Map(["form",'input[type="range"]','input[type="number"]',"button","#preview-kappa",...toggles,'p[role="status"]'].map(k=>[k,new Control()]));
 for(const key of toggles)nodes.get(key).checked=key!=="#variable-ekman";
 nodes.get("#preview-kappa").valueAsNumber=1000;
 return {innerHTML:"",querySelector:key=>nodes.get(key),nodes};
}
test("seven controls are ordered, complete defaults are visible, and combined restrictions are gone",()=>{
 const p=panel(),c=new DampingControls(p,{},async()=>{});
 const labels=["Atmospheric heat forcing","Ekman heating","Surface damping γ","Horizontal advection","Variable Ekman circulation (PCs)","> Obduction","Horizontal diffusion κ"];
 const indices=labels.map(s=>p.innerHTML.indexOf(s));assert(indices.every(i=>i>=0));assert.deepEqual([...indices].sort((a,b)=>a-b),indices);
 for(const key of toggles)assert.match(p.innerHTML,new RegExp(`id="${key.slice(1)}" type="checkbox"${key==="#variable-ekman" ? ">" : " checked"}`));
 assert.match(p.innerHTML,/16.072239642825945/);assert.match(p.innerHTML,/Fixed H · January 1979 initialization · historical atmospheric PCs · zero subsurface anomaly · 0.5° preview/);
 assert.match(p.innerHTML,/OFF retains the mean circulation/);assert.match(p.innerHTML,/Net upward exchange inferred from the same coarse horizontal face transports/);
 assert.doesNotMatch(p.innerHTML,/preview-process|not yet available|combined-explanation/);c.destroy();
});
test("all independent process combinations submit unchanged choices with the paired closure",async()=>{
 const original=globalThis.fetch;let posted;
 globalThis.fetch=async(url,options)=>{assert.equal(url,"/api/run");posted=JSON.parse(options.body);return Response.json({detail:"controlled stop"},{status:400});};
 try {for(let mask=0;mask<32;mask++){
  const p=panel(),c=new DampingControls(p,{},async()=>{});
  toggles.forEach((key,i)=>{p.nodes.get(key).checked=Boolean(mask & (1<<i));});
  const before=toggles.map(key=>p.nodes.get(key).checked);
  p.nodes.get("form").dispatchEvent(new Event("submit",{cancelable:true}));
  assert.equal(p.nodes.get("button").disabled,true);
  for(const key of toggles)assert.equal(p.nodes.get(key).disabled,true);
  await new Promise(resolve=>setTimeout(resolve,0));
  assert.deepEqual(posted,{mode:"preview",gamma_w_m2_k:16,kappa_m2_s:1000,atmospheric_forcing:before[0],ekman_mean_gradient:before[1],advection:before[2],ekman_forcing:before[3]?"pc":"mean",obduction:before[4],obduction_scheme:"paired",max_coupling_days:3});
  assert.deepEqual(toggles.map(key=>p.nodes.get(key).checked),before,"no silent resets");
  assert.equal(p.nodes.get("button").disabled,false);c.destroy();
 }} finally {globalThis.fetch=original;}
});
test("gamma and kappa zero submit stationary ablation and slider/number synchronize",async()=>{
 const p=panel(),c=new DampingControls(p,{},async()=>{});
 const slider=p.nodes.get('input[type="range"]'),number=p.nodes.get('input[type="number"]');
 slider.value="0";slider.dispatchEvent(new Event("input"));assert.equal(number.value,"0");
 number.valueAsNumber=16.072239642825945;number.dispatchEvent(new Event("input"));assert.equal(slider.value,"16");
 number.valueAsNumber=0;p.nodes.get("#preview-kappa").valueAsNumber=0;for(const key of toggles)p.nodes.get(key).checked=false;
 const original=globalThis.fetch;let request;globalThis.fetch=async(url,options)=>{request=JSON.parse(options.body);return Response.json({detail:"stop"},{status:400});};
 try {p.nodes.get("form").dispatchEvent(new Event("submit",{cancelable:true}));await new Promise(resolve=>setTimeout(resolve,0));assert.equal(request.gamma_w_m2_k,0);assert.equal(request.kappa_m2_s,0);assert.equal(request.atmospheric_forcing,false);assert.equal(request.ekman_mean_gradient,false);assert.equal(request.advection,false);assert.equal(request.obduction,false);} finally {c.destroy();globalThis.fetch=original;}
});
test("application retains model-only previews, Static datasets and pinned collection",async()=>{
 const main=await readFile(new URL("../src/main.ts",import.meta.url),"utf8");
 assert.match(main,/experimentId = "static"/);assert.match(main,/fixed\.frame\(selected\)/);assert.match(main,/: experiment!\.frame\(index, "model"\)/);assert.match(main,/isS02\(\) \? experiment.frame\(index, selected as ExperimentLayer\)/);
 assert.match(main,/comparison-control"\)\.hidden = !isStatic\(\) && !paintCollection\(\)/);
 assert.match(main,/playback"\)\.hidden = isStatic\(\)/);assert.match(main,/controls\.setType\(field\.colorScale, true\)/);
 assert.match(main,/sstInformation\(experiment.entry.name, experiment.data.manifest\)/);assert.match(main,/element\("description"\)\.hidden = summary !== null/);assert.doesNotMatch(main,/colour reference:|paired net exchange|provisional ERA5 surface proxy/);assert.doesNotMatch(main,/InteractiveData|nativeData|runSimulation|0\.25/);
});


test("default preview keeps both PC heat sources on and selects mean circulation",async()=>{
 const p=panel(),c=new DampingControls(p,{},async()=>{});let posted;
 const original=globalThis.fetch;globalThis.fetch=async(url,options)=>{posted=JSON.parse(options.body);return Response.json({detail:"validation stop"},{status:400});};
 try {p.nodes.get("form").dispatchEvent(new Event("submit",{cancelable:true}));await new Promise(resolve=>setTimeout(resolve,0));
 assert.equal(posted.ekman_forcing,"mean");assert.equal(posted.atmospheric_forcing,true);assert.equal(posted.ekman_mean_gradient,true);
 assert.equal(posted.advection,true);assert.equal(posted.obduction,true);assert.equal(posted.kappa_m2_s,1000);
 assert.equal(p.nodes.get("#variable-ekman").checked,false);
 } finally {globalThis.fetch=original;c.destroy();}
});
