const fs=require('fs'),vm=require('vm'),assert=require('assert');
const p='/Users/sasenefrem/.codex/visualizations/2026/11/21/01a1fc02-432e-7c92-a6c8-f22de9e6d884/vhh-ancestry-examples.html';
const html=fs.readFileSync(p,'utf8'),markup=html.split('<script>')[0],js=html.split('<script>')[1].split('</script>')[0];
new vm.Script(js);
const nodes=[];
for(const match of markup.matchAll(/<([a-zA-Z][\w-]*)\b[^>]*>/g)){
 const attrs={};for(const a of match[0].matchAll(/([\w-]+)="([^"]*)"/g))attrs[a[1]]=a[2];
 const dataset={};for(const[k,v]of Object.entries(attrs))if(k.startsWith('data-'))dataset[k.slice(5)]=v;
 nodes.push({attrs,dataset,innerHTML:'',textContent:'',hidden:false,value:'',listeners:{},classList:{toggle(){}},setAttribute(k,v){this.attrs[k]=v;},addEventListener(k,f){this.listeners[k]=f;}});
}
const byId=id=>{const n=nodes.find(n=>n.attrs.id===id);assert(n,'Missing element '+id);return n;};
const root=byId('vhh-ancestry-examples');root.querySelector=s=>byId(s.slice(1));root.querySelectorAll=s=>nodes.filter(n=>s.slice(1,-1)in n.attrs);
const events={},saved=[];const win={addEventListener(k,f){events[k]=f;},openai:{setWidgetState(s){saved.push(s);return Promise.resolve();}}};
vm.runInNewContext(js,{document:{getElementById:byId},window:win});
assert(byId('vha-reference-detail').textContent.includes('FERG'));
assert(byId('vha-panel-origins').hidden===false);
assert((byId('vha-origin-sequence').innerHTML.match(/class="vha-letter"/g)||[]).length===123);
assert((byId('vha-origin-codons').innerHTML.match(/class="vha-letter"/g)||[]).length===16);
for(const overlay of['regions','tetrad','genes']){
 nodes.find(n=>n.dataset.origin===overlay).listeners.click();
 assert(saved.at(-1).modelContent.origin_overlay===overlay);
 const m=byId('vha-origin-sequence').innerHTML;
 assert((m.match(/class="vha-letter"/g)||[]).length===123);
 if(overlay==='tetrad')assert((m.match(/class="vha-residue vha-tetrad"/g)||[]).length===4);
 if(overlay==='genes'){
  assert((m.match(/class="vha-residue vha-origin-v"/g)||[]).length===96);
  assert((m.match(/class="vha-residue vha-origin-d"/g)||[]).length===2);
  assert((m.match(/class="vha-residue vha-origin-dj"/g)||[]).length===1);
  assert((m.match(/class="vha-residue vha-origin-j"/g)||[]).length===15);
 }
}
assert(byId('vha-template-match').textContent==='95/96 positions match · L2 → V2');
assert((byId('vha-template-sequence').innerHTML.match(/class="vha-letter"/g)||[]).length===96);
for(const overlay of['tetrad','vernier','cdrs','whole']){
 nodes.find(n=>n.dataset.germline===overlay).listeners.click();
 assert(saved.at(-1).modelContent.germline_overlay===overlay);
 const markup=byId('vha-template-sequence').innerHTML;
 assert((markup.match(/class="vha-letter"/g)||[]).length===96);
 if(overlay==='tetrad')assert((markup.match(/class="vha-residue vha-tetrad"/g)||[]).length===4);
 if(overlay==='vernier')assert((markup.match(/class="vha-residue vha-vernier"/g)||[]).length===17);
 if(overlay==='cdrs')assert((markup.match(/class="vha-residue vha-cdr[12]"/g)||[]).length===16);
}
for(const focus of['vernier','cdrs','tetrad']){
 nodes.find(n=>n.dataset.focus===focus).listeners.click();assert(saved.at(-1).modelContent.reference_focus===focus);assert(byId('vha-reference-rows').innerHTML.includes('IGHV3S61*01'));
}
for(const t of['FERG','FARG','FGRG','FERA']){nodes.find(n=>n.dataset.tetrad===t).listeners.click();assert(saved.at(-1).modelContent.observed_tetrad===t);}
for(const L of[11,12,15,16,18,19,21]){
 byId('vha-length-select').listeners.change({target:{value:String(L)}});assert(byId('vha-loop-count').textContent.startsWith(String(L)));assert((byId('vha-loop-cdr3').innerHTML.match(/class="vha-letter"/g)||[]).length===L);
}
for(const tab of['origins','template','reference','ancestry','length','species']){
 nodes.find(n=>n.dataset.example===tab).listeners.click();assert(byId('vha-panel-'+tab).hidden===false);assert(saved.at(-1).modelContent.tab===tab);
}
events['openai:set_globals']({detail:{globals:{widgetState:{version:3,tab:'length',focus:'vernier',tetrad:'FARG',length:11}}}});
assert(byId('vha-loop-count').textContent.startsWith('11'));assert(byId('vha-panel-length').hidden===false);
assert(!html.includes('__VHH_EXAMPLE_DATA__'));assert(!html.includes('<html'));assert(Buffer.byteLength(html)<1000000);
console.log('Passed: 123-aa V/D/J map; 16 CDR3 codons; 3 origin overlays; 96-residue inherited template; 4 tetrad / 17 vernier / 16 CDR1+2 highlights; 95/96 observed matches; six tabs; state restoration; fragment contract. Layout was not browser-tested.');
