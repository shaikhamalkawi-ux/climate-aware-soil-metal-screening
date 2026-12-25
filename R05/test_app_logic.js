const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync(process.argv[2]||require('path').join(__dirname,'index.html'),'utf8');
const js=html.match(/<script>\s*([\s\S]*?)<\/script>/)[1];
const defaults={country:'FRA',budget:'0.25',rule:'joint',slack:'0.01'};
const elements={};const document={getElementById(id){if(!elements[id])elements[id]={value:defaults[id]||'',innerHTML:'',textContent:'',addEventListener(k,f){this[k]=f}};return elements[id]}};
const context=vm.createContext({document,console});vm.runInContext(js,context);
const data=vm.runInContext('DATA',context),rules=[...new Set(data.policies.map(x=>x.rule))];let interactions=0;
for(const c of ['FRA','SPA','GER','ITA'])for(const b of [.1,.25,.4])for(const r of rules)for(const t of [0,.01,.05]){
 elements.country.value=c;elements.budget.value=String(b);elements.rule.value=r;elements.slack.value=String(t);elements.country.change();
 const row=data.policies.find(x=>x.country===c&&x.fraction===b&&x.rule===r);assert(row);
 assert(elements.metrics.innerHTML.includes((100*row.actual_min).toFixed(2)+'%'));
 assert(elements.metrics.innerHTML.includes(row.k+' / '+row.n));
 const sel=[...elements.map.innerHTML.matchAll(/<circle[^>]*fill="#176f68"[^>]*data-id="(\d+)"/g)].map(m=>+m[1]).sort((a,b)=>a-b);
 assert.deepStrictEqual(sel,row.selected_ids.split(',').map(Number).sort((a,b)=>a-b));
 assert.equal((elements.bars.innerHTML.match(/class="barrow /g)||[]).length,9);
 assert.equal((elements.envelopes.innerHTML.match(/<tr>/g)||[]).length,9);
 interactions++;
}
assert(elements.stationtext.textContent.includes('42,220'));console.log(JSON.stringify({status:'PASS',interactions,real_country_cases:12,method:'Node VM, all DOM rendering and selection callbacks, no browser layout',station_audit:true}));
