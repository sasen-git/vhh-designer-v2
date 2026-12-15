const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const dir=process.cwd()+'/analysis/scaffold_conditioned_cdr3';
const html=fs.readFileSync(dir+'/results/report.html','utf8');
let strokes=0;
const context=new Proxy({}, {get:(target,key)=>key==='stroke'?()=>{strokes++;}:target[key]??(()=>{}),set:(t,k,v)=>(t[k]=v,true)});
const attrs=text=>Object.fromEntries([...text.matchAll(/([\w-]+)="([^"]*)"/g)].map(m=>[m[1],m[2]]));
class El {
 constructor(a={}){this.attributes={...a};this.dataset={};for(const[k,v]of Object.entries(a))if(k.startsWith('data-'))this.dataset[k.slice(5)]=v;this.hidden=false;this.checked=true;this.disabled=false;this.value='';this.children=[];this.options=[];this.classList={toggle(){}};}
 set innerHTML(s){this._html=s;this.children=[...s.matchAll(/<button\b([^>]*)>([\s\S]*?)<\/button>/g)].map(m=>new El(attrs(m[1])));this.options=[...s.matchAll(/<option\b([^>]*)>/g)].map(m=>attrs(m[1]));if(this.options.length)this.value=this.options[0].value;}
 get innerHTML(){return this._html||'';}
 querySelectorAll(selector){assert.equal(selector,'button');return [...this.children,...(this.body?.children||[])];}
 querySelector(selector){assert.equal(selector,'tbody');return this.body||(this.body=new El());}
 setAttribute(k,v){this.attributes[k]=v;}
 addEventListener(){} getContext(){return context;}getBoundingClientRect(){return {width:700,height:470};}setPointerCapture(){}
}
const els={};for(const m of html.matchAll(/<[\w]+\b[^>]*\bid="([^"]+)"[^>]*>/g))els[m[1]]=new El();
els['report-data'].textContent=html.match(/<script id="report-data" type="application\/json">([\s\S]*?)<\/script>/)[1];
for(const m of html.matchAll(/<select id="([^"]+)"[^>]*>([\s\S]*?)<\/select>/g))els[m[1]].innerHTML=m[2];
const nav=[...html.match(/<nav[\s\S]*?<\/nav>/)[0].matchAll(/<button\b([^>]*)>/g)].map(m=>new El(attrs(m[1])));
const panels=[...html.matchAll(/<section\b([^>]*)>/g)].map(m=>{const a=attrs(m[1]),el=els[a.id];el.id=a.id;el.hidden=/\bhidden\b/.test(m[1]);return el;});
const document={getElementById:id=>{assert.ok(els[id],id);return els[id];},querySelectorAll:s=>s==='nav button'?nav:s==='section[role=tabpanel]'?panels:s==='.residue'?els.sequence.children:(()=>{throw new Error(s)})()};
const scope={document,window:{devicePixelRatio:1,addEventListener(){}},requestAnimationFrame:fn=>fn(),console};
vm.createContext(scope);const scripts=[...html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map(m=>m[1]);assert.equal(scripts.length,1);vm.runInContext(scripts[0],scope);
for(const b of nav){assert.equal(typeof b.onclick,'function');b.onclick();assert.equal(els[b.dataset.tab].hidden,false);assert.equal(panels.filter(p=>!p.hidden).length,1);assert.equal(b.attributes['aria-selected'],'true');}

nav.find(b=>b.dataset.tab==='explorer').onclick();
const counts={primary:9,all:43};let modelsChecked=0,residueClicks=0,failuresVisible=0;
for(const[filter,n]of Object.entries(counts)){
 els.filter.value=filter;els.filter.onchange();assert.equal(els.caseSelect.options.length,n);
 for(const option of [...els.caseSelect.options]){
  els.caseSelect.value=option.value;els.caseSelect.onchange();
  for(const model of [...els.modelB.options]){
   els.modelB.value=model.value;els.modelB.onchange();modelsChecked++;
   assert.ok(els.comparisonInfo.innerHTML.includes(model.value));
   if(els.comparisonInfo.innerHTML.includes('Quality screen FAILED'))failuresVisible++;
  }
  els.sequence.children.forEach(b=>{b.onclick();residueClicks++;assert.ok(els.siteInfo.innerHTML.includes('IMGT'));});
 }
}
els.colour.value='region';els.colour.onchange();els.showRef.checked=false;els.showRef.onchange();els.reset.onclick();
els.viewer.onkeydown({key:'ArrowRight',preventDefault(){}});
assert.ok(strokes>0);
const result={status:'passed',tabs:nav.length,caseFilters:counts,modelsChecked,residueClicks,failuresVisible,canvasDrawingInvoked:strokes>0,scope:'JavaScript interaction checks with a simulated DOM; no browser rendering'};
fs.writeFileSync(dir+'/results/interaction_verification.json',JSON.stringify(result,null,2));
console.log(JSON.stringify(result,null,2));
