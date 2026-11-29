import {test} from "node:test";
import assert from "node:assert/strict";
import {readFile} from "node:fs/promises";
import {loadModule} from "./load-module.mjs";
const {ClearExperiments,selectionAfterClear}=await loadModule("../src/ui/ClearExperiments.ts");
class Button extends EventTarget {disabled=false;}
const settle=()=>new Promise(resolve=>setTimeout(resolve,0));
test("clearing requires counted confirmation and refreshes only after successful API deletion",async()=>{
 const button=new Button(),status={textContent:""},id="a".repeat(32),token="b".repeat(64),calls=[];let removed,confirmed;
 const ui=new ClearExperiments(button,status,async ids=>{removed=ids;},async(url,options)=>{calls.push([url,options]);return Response.json(url.endsWith("clear-plan")?{count:2,token}:{removed:[id],count:1});},message=>{confirmed=message;return true;});
 button.dispatchEvent(new Event("click"));await settle();assert.match(confirmed,/Delete 2 completed disposable previews/);assert.match(confirmed,/Static, pinned experiments/);
 assert.equal(calls[1][0],"/api/experiments/clear");assert.deepEqual(JSON.parse(calls[1][1].body),{token});assert.deepEqual(removed,[id]);assert.equal(button.disabled,false);ui.destroy();
});
test("cancel and empty plans never submit a deletion; errors preserve selection",async()=>{
 for(const [count,confirm] of [[0,true],[1,false]]){const button=new Button(),status={textContent:""};let deletes=0;
 const ui=new ClearExperiments(button,status,async()=>{throw new Error("Selection changed unexpectedly");},async(url)=>{if(!url.endsWith("clear-plan"))deletes++;return Response.json({count,token:"b".repeat(64)});},()=>confirm);
 button.dispatchEvent(new Event("click"));await settle();assert.equal(deletes,0);if(!count)assert.match(status.textContent,/No eligible/);ui.destroy();}
 const main=await readFile(new URL("../src/main.ts",import.meta.url),"utf8");const deleted="a".repeat(32),retained="b".repeat(32);
 assert.equal(selectionAfterClear(`preview_${deleted}`,[deleted]),"static");
 for(const selected of ["static","atlantic_paint_mean","atlantic_paint_variable",`preview_${retained}`])assert.equal(selectionAfterClear(selected,[deleted]),selected);
 assert.match(main,/selectionAfterClear\(experimentId, removed\)/);assert.match(main,/experimentSelector.value = nextSelection; await selectExperiment\(\)/);assert.match(main,/await refreshCatalogue\(\)/);
});
