const fs=require('fs'),vm=require('vm'),assert=require('assert');
const script=fs.readFileSync('index.html','utf8').match(/<script>([\s\S]*?)<\/script>/)[1];const elements={},downloads=[];
function fake(id){let value='',html='';return {get value(){return value},set value(v){value=String(v)},get innerHTML(){return html},set innerHTML(v){html=v;const first=v.match(/<option value="([^"]+)"/);if(first)value=first[1]},textContent:'',click(){downloads.push(this.download)}}}
elements.slack=fake('slack');elements.slack.value='exact';const sandbox={document:{getElementById:id=>elements[id]??(elements[id]=fake(id)),createElement:()=>fake('a')},URL:{createObjectURL:()=>'',revokeObjectURL:()=>{}},Blob:function(parts){assert(parts[0].includes('frame,k,metal'))},console};vm.createContext(sandbox);vm.runInContext(script,sandbox);let cases=0;
const D=vm.runInContext('D',sandbox);
for(const f of [...new Set(D.c.map(x=>x.frame))]){
 elements.frame.value=f;elements.frame.onchange();
 for(const k of D.c.filter(x=>x.frame===f).map(x=>x.k)){
  elements.budget.value=k;elements.budget.onchange();
  for(const m of [...new Set(D.e.filter(x=>x.frame===f).map(x=>x.metal))]){
   elements.metal.value=m;elements.metal.onchange();
   for(const z of ['exact','near']){
    elements.slack.value=z;elements.slack.onchange();
    const r=D.e.find(x=>x.frame===f&&x.k===k&&x.metal===m);
    assert(elements.summary.innerHTML.includes((100*r[z+'_min']).toFixed(2)+'%'));assert(elements.lower.textContent===r[z+'_min_ids'].replaceAll(',',', '));assert(elements.upper.textContent===r[z+'_max_ids'].replaceAll(',',', '));cases++;
   }
  }
 }
}
elements.download.onclick();assert(downloads.length===1);
console.log(JSON.stringify({status:'PASS',cases,export:downloads[0],scope:'JavaScript and simulated DOM interaction, not a real browser rendering'}));
