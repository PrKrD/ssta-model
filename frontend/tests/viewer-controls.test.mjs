import {test} from "node:test";
import assert from "node:assert/strict";
import {readFile} from "node:fs/promises";
import {loadModule} from "./load-module.mjs";
const {DampingControls}=await loadModule("../src/ui/DampingControls.ts");
// Small event-target fixture exercises the actual control handlers without a DOM dependency.
class Control extends EventTarget {value="";valueAsNumber=16;disabled=false;hidden=false;checked=false;textContent="";}
function panel(){
  const nodes=new Map(["form",'input[type="range"]','input[type="number"]',"button","#preview-kappa","#preview-process","#ekman-forcing","#combined-explanation","#obduction-explanation","#ekman-control","#ekman-gradient-control","#ekman-mean-gradient",'p[role="status"]'].map(key=>[key,new Control()]));
  nodes.get("#preview-process").value="advection";nodes.get("#ekman-forcing").value="mean";nodes.get("#preview-kappa").valueAsNumber=1000;
  return {innerHTML:"",querySelector:key=>nodes.get(key),nodes};
}
const change=(control,value)=>{control.value=value;control.dispatchEvent(new Event("change"));};
test("single preview interface has four ordered processes, default advection and no native mode",()=>{
  const p=panel(),controls=new DampingControls(p,{},async()=>{});
  assert.match(p.innerHTML,/Fast 0.5° SST simulation/);assert.doesNotMatch(p.innerHTML,/simulation-mode|0\.25/);
  const process=p.innerHTML.match(/id="preview-process">(.*?)<\/select>/s)[1];
  assert.deepEqual([...process.matchAll(/value="(.*?)"/g)].map(m=>m[1]),["none","advection","obduction","combined"]);
  assert.match(process,/value="advection" selected/);assert.match(process,/Advection \+ obduction — not yet available/);
  assert.match(p.innerHTML,/horizontal and vertical transport budgets must be made consistent/);
  controls.destroy();
});
test("combined disables Run, hides Ekman and never submits, including a synthetic submit bypass",async()=>{
  const p=panel(),controls=new DampingControls(p,{},async()=>{}),process=p.nodes.get("#preview-process");
  const original=globalThis.fetch;let requests=0;globalThis.fetch=async()=>{requests++;throw new Error("Unexpected request");};
  try {
    change(process,"combined");assert.equal(p.nodes.get("button").disabled,true);assert.equal(p.nodes.get("#combined-explanation").hidden,false);
    assert.equal(p.nodes.get("#ekman-control").hidden,true);assert.equal(p.nodes.get("#ekman-forcing").disabled,true);
    p.nodes.get("form").dispatchEvent(new Event("submit",{cancelable:true}));
    p.nodes.get("button").disabled=false;
    p.nodes.get("form").dispatchEvent(new Event("submit",{cancelable:true}));
    await new Promise(resolve=>setTimeout(resolve,0));assert.equal(requests,0);
    for(const supported of ["none","obduction","advection"]){change(process,supported);assert.equal(p.nodes.get("button").disabled,false);assert.equal(p.nodes.get("#combined-explanation").hidden,true);assert.equal(p.nodes.get("#ekman-control").hidden,supported!=="advection");}
  } finally {controls.destroy();globalThis.fetch=original;}
});
test("supported UI paths submit preview flags and both Ekman choices without a native request",async()=>{
  const original=globalThis.fetch,posted=[];globalThis.fetch=async(url,options)=>{assert.equal(url,"/api/run");posted.push(JSON.parse(options.body));return Response.json({detail:"Synthetic stop before integration"},{status:400});};
  try {
    for(const [process,ekman] of [["none","pc"],["obduction","pc"],["advection","mean"],["advection","pc"]]){
      const p=panel(),controls=new DampingControls(p,{},async()=>{});
      change(p.nodes.get("#preview-process"),process);change(p.nodes.get("#ekman-forcing"),ekman);
      p.nodes.get("form").dispatchEvent(new Event("submit",{cancelable:true}));
      await new Promise(resolve=>setTimeout(resolve,0));
      assert.deepEqual(posted.at(-1),{mode:"preview",gamma_w_m2_k:16,kappa_m2_s:1000,advection:process==="advection",obduction:process==="obduction",ekman_forcing:process==="advection"?ekman:"mean"});
      assert.equal(p.nodes.get("button").disabled,false);controls.destroy();
    }
  } finally {globalThis.fetch=original;}
});
test("application shows only model preview frames, hides Dataset and restores Static controls",async()=>{
  const main=await readFile(new URL("../src/main.ts",import.meta.url),"utf8");
  assert.match(main,/experimentId = "static"/);assert.match(main,/fixed\.frame\(selected\) : experiment!\.frame\(index, "model"\)/);
  assert.match(main,/comparison-control"\)\.hidden = !isStatic\(\) && !paintCollection\(\)/);
  assert.match(main,/playback"\)\.hidden = isStatic\(\)/);assert.match(main,/selected = id === "static" \? "depth" : entry\?\.kind === "paint-drop-collection"/);
  assert.match(main,/controls\.setType\(field\.colorScale, true\)/);
  assert.doesNotMatch(main,/InteractiveData|nativeData|runSimulation|0\.25/);
});
test("future horizontal advection defaults explicitly to PC Ekman while legacy API requests stay separate",async()=>{
 const p=panel(),controls=new DampingControls(p,{},async()=>{});
 assert.match(p.innerHTML,/<option value="pc" selected>/);
 controls.destroy();
});

test("mean-gradient heating is opt-in, limited to PC advection and submitted explicitly",async()=>{
 const p=panel(), controls=new DampingControls(p,{},async()=>{});
 const check=p.nodes.get("#ekman-mean-gradient"),ekman=p.nodes.get("#ekman-forcing");
 assert.equal(check.checked,false);assert.equal(check.disabled,true);
 change(ekman,"pc");assert.equal(check.disabled,false);check.checked=true;
 const original=globalThis.fetch;let posted;
 globalThis.fetch=async(url,options)=>{posted=JSON.parse(options.body);return Response.json({detail:"test stop"},{status:400});};
 try {p.nodes.get("form").dispatchEvent(new Event("submit",{cancelable:true}));await new Promise(resolve=>setTimeout(resolve,0));assert.equal(posted.ekman_mean_gradient,true);assert.equal(posted.ekman_forcing,"pc");
 change(p.nodes.get("#preview-process"),"obduction");assert.equal(check.checked,false);assert.equal(check.disabled,true);
 } finally {globalThis.fetch=original;controls.destroy();}
});
