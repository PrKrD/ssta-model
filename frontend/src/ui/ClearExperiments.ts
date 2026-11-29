export function selectionAfterClear(selected:string,removed:readonly string[]):string {
  return removed.some(id=>selected===`preview_${id}`) ? "static" : selected;
}

/** Confirm an independently calculated deletion plan; never submit file paths. */
export class ClearExperiments {
  private events=new AbortController();
  constructor(button:HTMLButtonElement,status:HTMLElement,onCleared:(removed:string[])=>Promise<void>,fetcher:typeof fetch=fetch,confirm:(message:string)=>boolean=message=>window.confirm(message)){
    button.addEventListener("click",()=>{
      if(button.disabled)return;
      button.disabled=true;
      void (async()=>{
        const response=await fetcher("/api/experiments/clear-plan",{cache:"no-store"});
        if(!response.ok)throw new Error("Unable to inspect disposable experiments");
        const plan=await response.json();
        if(!Number.isInteger(plan.count)||plan.count<0||typeof plan.token!=="string"||!/^[a-f0-9]{64}$/.test(plan.token))throw new Error("Invalid deletion plan");
        if(!plan.count){status.textContent="No eligible completed disposable previews to clear. Static and pinned experiments remain.";return;}
        if(!confirm(`Delete ${plan.count} completed disposable preview${plan.count===1?"":"s"}? Static, pinned experiments, protected scientific runs, active jobs and shared caches will remain.`))return;
        const cleared=await fetcher("/api/experiments/clear",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify({token:plan.token})});
        const result=await cleared.json();
        if(!cleared.ok)throw new Error(result.detail??"Unable to clear previews");
        if(!Array.isArray(result.removed)||result.removed.some((id:unknown)=>typeof id!=="string"||!/^[a-f0-9]{32}$/.test(id)))throw new Error("Invalid cleared-run response");
        await onCleared(result.removed);
        status.textContent=`Cleared ${result.removed.length} disposable previews. Static and pinned experiments remain.`;
      })().catch(error=>{status.textContent=String(error);}).finally(()=>{button.disabled=false;});
    },{signal:this.events.signal});
  }
  destroy():void{this.events.abort();}
}
