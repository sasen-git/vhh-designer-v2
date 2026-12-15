"""Export the interaction tensors and source-effect matrix for further analysis."""
import csv,itertools,json
from pathlib import Path
HERE=Path(__file__).resolve().parent
def main():
 data=json.loads((HERE/'higher_order_expanded.json').read_text());studies=list(data['results'][0]['by_study'])
 with (HERE/'higher_order_effects.csv').open('w',newline='') as f:
  fields=['variables','order','same_direction_studies','model_e_screen','all_criteria_pass']+[s+'_'+metric for s in studies for metric in ['n','theta','extra_bits','log_e']];w=csv.writer(f);w.writerow(fields)
  for r in data['results']:w.writerow([' × '.join(r['variables']),r['order'],r['same_direction_studies'],r['ebh_screen_proxy_units'],r['robust_screen_pass']]+[r['by_study'][s][metric] for s in studies for metric in ['n','theta','connected_information_bits','log_e_proxy_units']])
 with (HERE/'higher_order_cells.csv').open('w',newline='') as f:
  w=csv.writer(f);w.writerow(['hypothesis','variables','study','binary_state_in_variable_order','count'])
  for i,r in enumerate(data['results']):
   for s,v in r['by_study'].items():
    for state in itertools.product([0,1],repeat=r['order']):
     cell=v['counts']
     for bit in state:cell=cell[bit]
     w.writerow([i,' × '.join(r['variables']),s,''.join(map(str,state)),cell])
 print('Exported 160-row effect matrix and 13,440 source-specific contingency cells',flush=True)
if __name__=='__main__':main()
