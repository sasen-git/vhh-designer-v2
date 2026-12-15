import concurrent.futures,json,urllib.request,urllib.parse,pathlib,time
P=pathlib.Path(__file__).resolve().parent;R=P.parents[1];studies=json.load(open(R/'analysis/pattern_discovery/data_manifest.json'))['known_studies']
def one(s):
 u='https://www.ebi.ac.uk/ena/portal/api/filereport?'+urllib.parse.urlencode({'accession':s,'result':'read_run','fields':'run_accession,study_accession,sample_accession,scientific_name,sample_title,study_title','format':'json'})
 try:
  data=json.load(urllib.request.urlopen(u,timeout=40));return s,{'url':u,'data':data}
 except Exception as e:return s,{'error':str(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:d=dict(pool.map(one,studies))
(P/'references/run_metadata.json').write_text(json.dumps(d,indent=2));print({s:len(v.get('data',[])) for s,v in d.items()})
