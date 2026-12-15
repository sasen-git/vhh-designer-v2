// Pure source-level UI logic test: no browser, networking or UI automation.
const fs = require('fs');
const path = require('path');
const vm = require('vm');
const root = path.join(__dirname, 'results/tetrad_site_identity');
const html = fs.readFileSync(path.join(root, 'tetrad-site-analysis.html'), 'utf8');
const script = html.match(/<script>([\s\S]*?)<\/script>/)[1];
const data = JSON.parse(fs.readFileSync(path.join(root, 'report_data.json'), 'utf8'));
const nodes = Object.fromEntries(['tetrad','cohort','weight','sequence','context','charts','triplets','all-aa'].map(id => [id, {value:'',innerHTML:'',textContent:'',addEventListener(){}}]));
nodes.tetrad.value='FERG'; nodes.cohort.value='repertoire'; nodes.weight.value='balanced';
const context = vm.createContext({document:{getElementById(id){return nodes[id];}}, console});
vm.runInContext(script,context,{timeout:10000});
let views=0;
for (const key of Object.keys(data)) {
  const [cohort,tetrad]=key.split('|');
  for(const weight of ['pooled','balanced']) {
    nodes.cohort.value=cohort;nodes.tetrad.value=tetrad;nodes.weight.value=weight;
    vm.runInContext('render()',context,{timeout:1000});
    const output=nodes.charts.innerHTML+nodes.triplets.innerHTML+nodes['all-aa'].innerHTML;
    if (/NaN|undefined|Infinity/.test(output)) throw new Error('Invalid values: '+key+' '+weight);
    if((nodes.charts.innerHTML.match(/<svg /g)||[]).length!==3)throw new Error('Missing site panels: '+key);
    if(!nodes.context.textContent.includes(tetrad))throw new Error('Wrong tetrad label');
    views++;
  }
}
nodes.cohort.value='structures';nodes.tetrad.value='AAAA';vm.runInContext('render()',context);
if(!nodes.context.textContent.startsWith('No valid observations'))throw new Error('Missing-data state is incorrect');
if(nodes.charts.innerHTML)throw new Error('Stale data in empty state');
const result={view_combinations_passed:views,missing_data_state_passed:true,
  scope:'Source-level render logic only. Exported scientific charts inspected separately.',
  browser_preview:'Not performed: the app browser blocks local-file URLs.'};
fs.writeFileSync(path.join(root,'report_logic_verification.json'),JSON.stringify(result,null,2)+'\n');
console.log(JSON.stringify(result,null,2));
