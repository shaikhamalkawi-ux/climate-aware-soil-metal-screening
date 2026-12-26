const fs=require('fs'), vm=require('vm'), assert=require('assert');
const html=fs.readFileSync(process.argv[2]||'R10/public/index.html','utf8');
const script=html.match(/<script>([\s\S]+?)<\/script>/)[1];
class E {constructor(id){this.id=id;this.items=[];this.events={};this._value='';this.innerHTML='';this.textContent=''}get value(){return this._value}set value(v){this._value=String(v)}append(o){this.items.push(o);if(this.items.length===1)this.value=o.value}replaceChildren(){this.items=[];this.value=''}addEventListener(a,fn){this.events[a]=fn}}
const el={};for(const m of html.matchAll(/id="([^"]+)"/g))el[m[1]]=new E(m[1]);
for(const [id,value] of Object.entries({budget:'.25',pol:'robust',fam:'nominal',alpha:'.2',share9:'.3333333333333333',err9:'.01'}))el[id].value=value;
const ctx=vm.createContext({document:{getElementById:id=>{assert(el[id],id);return el[id]},createElement:()=>new E('option')},console});
vm.runInContext(script,ctx);
const js=(x)=>vm.runInContext(x,ctx);
const set=(id,value)=>{el[id].value=value;if(el[id].events.change)el[id].events.change()};
let count=0;const data=js('D');
for(const frame of [...new Set(data.transfer.map(x=>x.frame))])for(const budget of [.1,.25,.4]){
 set('frame',frame);set('budget',budget);
 const row=data.transfer.find(x=>x.frame===frame&&x.budget===budget&&x.policy==='magnetic');
 assert.equal(el.n.textContent,row.n);assert.equal(el.k.textContent,row.k);assert(el.bars.innerHTML.includes('Magnetic'));
 for(const policy of ['nominal','robust']){set('pol',policy);for(const x of data.pair.filter(x=>x.frame===frame&&x.budget===budget&&x.policy===policy)){set('metal',x.metal);assert(el.pairout.innerHTML.length>0);count++}}
 for(const alpha of [.1,.2]){set('alpha',alpha);assert(el.pilotout.innerHTML.length>0);count++}
 if(data.oracle.some(x=>x.frame===frame&&x.budget===budget)){assert(el.extout.innerHTML.includes('hindsight oracle'));count++}
}
for(const ff of ['FRA','SPA','GER','ITA'])for(const budget of [.1,.25,.4])for(const fam of ['nominal','robust']){
 set('ff',ff);set('budget',budget);set('fam',fam);
 for(const slack of [...new Set(data.family.filter(x=>x.family===fam).map(x=>x.slack))]){set('slack',slack);for(const metal of ['CD','CO','CR','CU','FE','MN','NI','PB','ZN']){set('fm',metal);assert(el.familyout.innerHTML.includes('R10 outer bounds'));count++}}
}
set('frame','HatchPointSurface');set('budget',.4);set('share9',.5);assert(el.pilot9out.innerHTML.includes('Abstain'));set('err9',.01);assert(el.direct9out.innerHTML.includes('+7.13 pp'));set('err9',.05);assert(el.direct9out.innerHTML.includes('unsupported'));assert(el.bench9out.innerHTML.includes('serial gap'));assert(el.rank9out.innerHTML.includes('Holds'));count+=5;assert(el.closureout.innerHTML.includes('648'));assert(el.bench10out.innerHTML.includes("7.26"));assert(el.usgs10out.innerHTML.includes("CS6"));set("scope10","external_only");assert(el.cal10out.innerHTML.includes("31/36"));assert(el.closureout.innerHTML.includes("187"));count+=4;console.log(JSON.stringify({interactive_state_checks:count,frames:new Set(data.transfer.map(x=>x.frame)).size,family_records:data.family.length,source_frames:data.sources.length,verified:true}));
