// Real 3Dmol parsing/styles with a simulated DOM/viewer; no WebGL rendering.
const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict'),path=require('node:path');
const dir=path.dirname(__filename),html=fs.readFileSync(dir+'/results/report.html','utf8');
// The previously shared template URL must lead to the populated report.
const entry=fs.readFileSync(dir+'/report_template.html','utf8');
assert.ok(entry.includes('http-equiv="refresh" content="0;url=results/report.html#structures"'));
assert.ok(entry.includes('href="results/report.html#structures"'));
assert.ok(!html.includes('__DATA__'),'report must contain the built structure data');
for(const m of html.matchAll(/<script\s+src="([^"]+)"/g))assert.ok(fs.existsSync(path.resolve(dir,'results',m[1])),'viewer library must exist at its report-relative path');
global.window=globalThis;global.location={search:''};
global.document={createElement:()=>({getContext:()=>null}),readyState:'loading',addEventListener(){}};
const molecular=require(dir+'/vendor/3Dmol-min.js');
const attrs=s=>Object.fromEntries([...s.matchAll(/([\w-]+)="([^"]*)"/g)].map(m=>[m[1],m[2]]));
class El{
 constructor(a={}){this.attributes={...a};this.style={};this.dataset={};this.children=[];this.options=[];this.value='';this.checked=false;for(const[k,v]of Object.entries(a))if(k.startsWith('data-'))this.dataset[k.slice(5)]=v;}
 set innerHTML(s){this._html=s;this.children=[...s.matchAll(/<button\b([^>]*)>/g)].map(m=>new El(attrs(m[1])));this.options=[...s.matchAll(/<option\b([^>]*)>/g)].map(m=>({...attrs(m[1]),selected:/\bselected\b/.test(m[1])}));if(this.options.length)this.value=(this.options.find(x=>x.selected)||this.options[0]).value;}
 get innerHTML(){return this._html||'';}querySelectorAll(s){assert.equal(s,'button');return this.children;}setAttribute(k,v){this.attributes[k]=v;}
}
const els={};for(const m of html.matchAll(/<[\w]+\b[^>]*\bid="([^"]+)"[^>]*>/g)){assert.ok(!els[m[1]],'duplicate id');els[m[1]]=new El(attrs(m[0]));els[m[1]].checked=/\bchecked\b/.test(m[0]);}
els['benchmark-data'].textContent=html.match(/<script id="benchmark-data" type="application\/json">([\s\S]*?)<\/script>/)[1];
for(const m of html.matchAll(/<select id="([^"]+)"[^>]*>([\s\S]*?)<\/select>/g))els[m[1]].innerHTML=m[2];
let renders=0,models=[],clickCallback;
const fakeViewer={getView:()=>[0,0,0,1,0,0,0,1],setView(){},removeAllModels(){models=[];},removeAllShapes(){},removeAllLabels(){},
 addModel(pdb,type){assert.equal(type,'pdb');const m=new molecular.GLModel(models.length);m.addMolData(pdb,type);assert.ok(m.selectedAtoms({}).length>500);const original=m.setClickable.bind(m);m.setClickable=(s,v,cb)=>{clickCallback=cb;original(s,v,cb);};models.push(m);return m;},
 addLine(x){assert.ok(Number.isFinite(x.start.x)&&Number.isFinite(x.end.z));},addLabel(){},getModelList:()=>models,zoomTo(){},render(){renders++;},spin(){},resize(){}};
const document={getElementById:id=>{assert.ok(els[id],id);return els[id];}};
const scope={document,window:{addEventListener(){}},$3Dmol:{createViewer:()=>fakeViewer},console};vm.createContext(scope);
const script=[...html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map(m=>m[1]);assert.equal(script.length,1);vm.runInContext(script[0],scope);
const data=JSON.parse(els['benchmark-data'].textContent);assert.equal(data.cases.length,5);
let interactions=0,residueClicks=0,styleChecks=0;
function checkStyles(c,m,byRegion=false,loopOnly=false,reference=true){
 assert.equal(models.length,reference?2:1);
 assert.ok(els['viewer-legend'].innerHTML.includes(data.models[m]));
 const h3=models[0].selectedAtoms({atom:'CA'}).filter(a=>c.regions[a.resi-1]==='CDR3');assert.ok(h3.length>0);
 for(const a of h3){assert.equal(a.style.cartoon.color,byRegion?'#c93686':data.colors[m]);assert.equal(a.style.cartoon.opacity,1);assert.notEqual(a.style.cartoon.style,'trace');}
 if(loopOnly)assert.ok(models[0].selectedAtoms({atom:'CA'}).filter(a=>c.regions[a.resi-1]!=='CDR3').every(a=>!a.style.cartoon));
 if(reference){const visible=models[1].selectedAtoms({atom:'CA'}).filter(a=>a.style.cartoon);assert.ok(visible.length>0);for(const a of visible){assert.equal(a.style.cartoon.color,'#77838c');assert.equal(a.style.cartoon.style,'trace');assert.ok(a.style.cartoon.thickness<=.2);assert.equal(a.style.cartoon.opacity,1);}}
 styleChecks++;
}
for(const c of data.cases){
 els['case-select'].value=c.id;els['case-select'].onchange();assert.ok(els['case-info'].innerHTML.includes(c.short));
 assert.equal(els.sequence.children.length,c.sequence.length);
 for(const m of ['nbforge','boltz','protenix']){
  els['model-select'].value=m;els['model-select'].onchange();interactions++;
  checkStyles(c,m);
  els['colour-select'].value='region';els['colour-select'].onchange();checkStyles(c,m,true);
  els['only-loop'].checked=true;els['only-loop'].onchange();checkStyles(c,m,true,true);
  els['only-loop'].checked=false;els['only-loop'].onchange();
  els['colour-select'].value='model';els['colour-select'].onchange();
  els['show-reference'].checked=false;els['show-reference'].onchange();checkStyles(c,m,false,false,false);
  els['show-reference'].checked=true;els['show-reference'].onchange();
  assert.ok(els.metrics.innerHTML.includes(c.results[m].top.cdr3_backbone_rmsd.toFixed(2)));
  for(const t of ['4','4.5','5']){els['threshold-select'].value=t;els['threshold-select'].onchange();assert.ok(els['contact-map'].innerHTML.includes('<svg'));assert.ok(!els['contact-map'].innerHTML.includes('NaN'));interactions++;}
  assert.ok(fs.existsSync(path.resolve(dir+'/results',els['pdb-download'].href)));
 }
 for(const b of els.sequence.children){b.onclick();assert.equal(b.attributes['aria-pressed'],'true');assert.ok(els['site-info'].innerHTML.includes('IMGT'));residueClicks++;}
 clickCallback({resi:56});assert.ok(els['site-info'].innerHTML.includes('PDB chain H residue 56'));
}
els['colour-select'].value='region';els['colour-select'].onchange();els['show-reference'].checked=false;els['show-reference'].onchange();assert.equal(models.length,1);
els['only-loop'].checked=true;els['only-loop'].onchange();els['reset-view'].onclick();els.spin.checked=true;els.spin.onchange();els.spin.checked=false;els.spin.onchange();
for(const m of html.matchAll(/href="#([^"]+)"/g))assert.ok(els[m[1]],'missing navigation target');
assert.equal(data.flexibility.length,40);
const result={passed:true,cases:5,case_model_threshold_interactions:interactions,residue_clicks:residueClicks,molecular_style_checks:styleChecks,structure_render_calls:renders,all_navigation_targets_exist:true,aligned_downloads_exist:true,template_entry_points_to_built_report:true,local_viewer_library_exists:true,scope:'Entry-page redirect and report assets checked; real 3Dmol PDB parsing, atom selection and molecular styles, with simulated DOM/viewer; actual browser/WebGL rendering not exercised.'};
fs.writeFileSync(dir+'/results/interaction_verification.json',JSON.stringify(result,null,2));console.log(JSON.stringify(result,null,2));
